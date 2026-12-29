"""Controlled geometry, applied masks, blocked additions and physical replay."""
import json

import numpy as np
import pytest

from gaussian_dynamics import v309_moving as moving, v310_controls as controls
from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v308_reference import Grid


def test_candidate_source_limits_selection_without_changing_the_scoring_rule():
    state, _, grid, _, config = moving.analytic_soc_fixture_v307()
    bridge = moving.PreparedSOCBridgeV308(config, None, grid.axes[0])
    _, native = moving._grow(state, bridge, [True], set())
    slot = "position:-1"
    alternative = next(t for t in native["trials"] if t["slot"] == slot)
    assert alternative["reason"] == "not_selected"
    child = dict(moving._dictionary(state, set()))[slot]
    born, restricted = moving._grow_from_candidates(state, bridge, [True], [(slot, child)])
    assert restricted == {"selected": slot, "trials": [dict(alternative, reason="admitted")]}
    assert born.ngaussian == 2
    np.testing.assert_array_equal(born.coefficients[1], np.zeros(4))


def test_activation_intervention_preserves_proposals_and_can_block_next_birth(monkeypatch):
    fixture = controls._model("central", "fixed")
    monkeypatch.setattr(controls, "_model", lambda case, frame: fixture)
    off, on = (controls.run_control_v310("central", "fixed", "A", arm, 3)
               for arm in ("delayed_7", "delayed_7_active"))
    dormant, active = off["checkpoints"], on["checkpoints"]
    assert dormant[:7] == active[:7]
    assert dormant[7]["state"] == active[7]["state"]
    assert dormant[7]["activation"] == active[7]["activation"]
    assert dormant[7]["activation"]["mask_after"] == [True, True]
    for path, applied in ((dormant, [True, False]), (active, [True, True])):
        assert path[7]["applied_before_birth"] == path[7]["metadata"]["active_shape_mask"] == applied
        assert all(s["active_shape_mask"] == applied for s in path[8]["propagations"])

    # Both arms request the same child even after the parent has moved.
    birth = dormant[8]["birth"]
    q0, p0 = controls.CASES["central"]
    assert dormant[8]["state"]["q"][0] != [q0]
    assert birth["geometry"] == active[8]["birth"]["geometry"]
    assert birth["geometry"]["q"] == pytest.approx([q0-1/np.sqrt(1.1)])
    assert birth["geometry"]["p"] == [p0]
    assert birth["selected"] == "position:-1"
    assert off["status"] == "complete" and dormant[-1]["time"] == .08
    assert len(dormant[-1]["metadata"]["packet_ids"]) == 7

    last = active[-1]
    assert on["status"] == "blocked" and last["time"] == .04
    assert last["birth"]["selected"] is None
    trial, = last["birth"]["trials"]
    assert trial["slot"] == last["birth"]["requested"] == "position:-1"
    assert trial["reason"] == "metric_rejected"
    assert last["state"] == last["propagations"][-1]["after"]
    assert last["metadata"]["packet_ids"] == ["g000000", "g000001"]
    assert last["metadata"]["next_packet_serial"] == 2


def test_replay_detects_resealed_change_to_proposed_geometry(monkeypatch):
    monkeypatch.setattr(moving, "GRID", Grid(3.5, .5))
    monkeypatch.setattr(controls, "TIMES", (0., .005))
    trace = controls.generate_trace(("displaced", "moving", "B", "early_7", 1))
    changed = json.loads(json.dumps(trace))
    changed["checkpoints"][1]["birth"]["geometry"]["q"][0] += .01
    with pytest.raises(ValueError, match="integrity"):
        controls.replay_control_v310(changed)
    changed.pop("fingerprint")
    changed["fingerprint"] = stable_hash_v294(changed)
    with pytest.raises(ValueError, match="diverged"):
        controls.replay_control_v310(changed)


@pytest.mark.parametrize("index,value", [(0, "invalid"), (1, "invalid"), (2, "C"),
                                         (3, "early_9"), (4, True), (4, 0), (4, 2.5)])
def test_invalid_control_or_mesh_rejected(index, value):
    args = ["central", "fixed", "A", "early_7", 5]
    args[index] = value
    with pytest.raises(ValueError):
        controls.run_control_v310(*args)
