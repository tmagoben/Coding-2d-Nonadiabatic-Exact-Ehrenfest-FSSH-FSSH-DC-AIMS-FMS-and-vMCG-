"""Active-tangent birth, full-metric activation and moving SOC replay controls."""
from dataclasses import replace
import json

import numpy as np
import pytest

from gaussian_dynamics import v309_moving as moving
from gaussian_dynamics.curved_basis_adaptation_v293 import TDVPMetricErrorV293
from gaussian_dynamics.molecular_active_v306 import (
    activate_molecular_shapes_v306, molecular_active_midpoint_step_v306,
    replay_active_step_v306, serialize_active_step_v306,
)
from gaussian_dynamics.molecular_hamiltonian_v301 import build_molecular_tdvp_snapshot_v301
from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v308_reference import Grid


@pytest.fixture(scope="module")
def model():
    initial, _, grid, _, config = moving.analytic_soc_fixture_v307()
    bridge = moving.PreparedSOCBridgeV308(config, None, grid.axes[0])
    born, birth = moving._grow(initial, bridge, [True], set())
    return initial, bridge, born, birth


def test_whole_spinor_birth_preserves_field_and_matches_independent_defect_drop(model):
    initial, bridge, born, birth = model
    assert len({r["slot"] for r in birth["trials"]}) == 12
    winner, = [r for r in birth["trials"] if r["reason"] == "admitted"]
    assert birth["selected"] == winner["slot"] == "momentum:+1"
    assert winner["rank"] == winner["dimension"] == 20
    assert winner["block_rank"] == 8
    assert winner["predicted_gain"] == max(r["predicted_gain"] for r in birth["trials"])
    np.testing.assert_array_equal(born.coefficients[:-1], initial.coefficients)
    np.testing.assert_array_equal(born.coefficients[-1], np.zeros(4))

    def defect(state, mask):
        ev = build_molecular_tdvp_snapshot_v301(state, bridge, bridge.grid, active_shape_mask=mask)
        # Direct least squares on the realified rectangular tangent bypasses
        # both the candidate Schur projection and the TDVP normal equations.
        j = ev.snapshot.jacobian
        a = np.vstack([j.real, j.imag])
        y = (-1j * ev.hpsi * np.sqrt(bridge.grid.quadrature.weights[:, None])).ravel()
        b = np.r_[y.real, y.imag]
        return ev.psi, np.linalg.norm(a @ np.linalg.lstsq(a, b, rcond=None)[0] - b)**2

    psi, before = defect(initial, [True])
    embedded, after = defect(born, [True, False])
    np.testing.assert_allclose(embedded, psi, rtol=0, atol=1e-15)
    for key in ("measured_gain", "predicted_gain"):
        assert winner[key] == pytest.approx(before-after, abs=1e-14, rel=0)


def test_second_birth_scores_against_dormant_coefficients_and_moving_parent(model):
    _, bridge, born, birth = model
    step = molecular_active_midpoint_step_v306(
        born, bridge, bridge.grid, .001, active_shape_mask=[True, False], require_full_rank=True,
    )
    evolved = step.after
    assert np.linalg.norm(evolved.coefficients[1]) > 0
    assert evolved.q[0, 0] != born.q[0, 0]
    for key in ("q", "p", "width_matrices", "chirp_matrices"):
        np.testing.assert_array_equal(getattr(evolved, key)[1], getattr(born, key)[1])
    used = {birth["selected"]}
    child, second = moving._grow(evolved, bridge, [True, False], used)
    assert child.ngaussian == 3 and len(second["trials"]) == 11
    assert not used.intersection(t["slot"] for t in second["trials"])
    winner, = [t for t in second["trials"] if t["reason"] == "admitted"]
    assert winner["rank"] == winner["dimension"] == 28
    np.testing.assert_array_equal(child.coefficients[:-1], evolved.coefficients)
    np.testing.assert_array_equal(child.width_matrices[-1], evolved.width_matrices[0])


def test_condition_cutoff_yields_no_event_instead_of_forcing_growth(model, monkeypatch):
    initial, bridge, _, _ = model
    monkeypatch.setattr(moving, "BIRTH_LIMIT", 1.)
    state, report = moving._grow(initial, bridge, [True], set())
    assert state is initial and report["selected"] is None
    assert len(report["trials"]) == 12
    assert all(t["reason"] == "metric_rejected" for t in report["trials"])


def test_zero_coefficient_child_cannot_be_forced_active(model):
    _, bridge, born, _ = model
    with pytest.raises(TDVPMetricErrorV293, match="rank loss"):
        molecular_active_midpoint_step_v306(born, bridge, bridge.grid, .001, require_full_rank=True)
    with pytest.raises(TDVPMetricErrorV293, match="rank loss"):
        activate_molecular_shapes_v306(born, bridge, bridge.grid, [True, True], require_full_rank=True)
    with pytest.raises(TDVPMetricErrorV293, match="rank loss"):
        moving._grow(born, bridge, [True, True], set())


def test_local_shape_rank_can_hide_global_metric_rank_loss(model):
    _, bridge, born, _ = model
    state = replace(born, p=np.array([[.3], [.9]]), coefficients=np.array([
        [1., 0., 0., 0.], [.003, 0., 0., 0.],
    ]))
    args = state, bridge, bridge.grid, [True, False]
    legacy, original = activate_molecular_shapes_v306(*args)
    active, audit = activate_molecular_shapes_v306(*args, require_full_rank=True)
    assert legacy.tolist() == [True, True] and "require_full_rank" not in original
    assert active.tolist() == [True, False] and audit["require_full_rank"] is True
    trial, = audit["trials"]
    assert trial["projected_shape_rank"] == 4 and trial["trial_metric_rank"] == 22
    assert trial["reason"] == "incomplete_active_metric"


@pytest.mark.parametrize("strict", [False, True])
def test_legacy_and_strict_step_receipts_replay(model, strict):
    _, bridge, born, _ = model
    step = molecular_active_midpoint_step_v306(
        born, bridge, bridge.grid, .001, active_shape_mask=[True, False], require_full_rank=strict,
    )
    assert ("require_full_rank" in step.receipt) == strict
    recovered = replay_active_step_v306(serialize_active_step_v306(step), bridge, bridge.grid)
    assert recovered.receipt == step.receipt


def test_rank_flag_must_be_boolean(model):
    state, bridge, _, _ = model
    with pytest.raises(ValueError, match="Boolean"):
        molecular_active_midpoint_step_v306(state, bridge, bridge.grid, .001, require_full_rank=1)
    with pytest.raises(ValueError, match="Boolean"):
        activate_molecular_shapes_v306(state, bridge, bridge.grid, [True], require_full_rank="False")


def test_replay_recomputes_resealed_candidate_decisions(monkeypatch):
    monkeypatch.setattr(moving, "GRID", Grid(3.5, .5))
    monkeypatch.setattr(moving, "TIMES", (0., .001, .002))
    monkeypatch.setattr(moving, "FORK", 1)
    trace = moving.moving_run_v309("central", "moving", "early", 1)
    assert moving.replay_moving_v309(json.loads(json.dumps(trace))) == trace
    trace["prefix"][0]["metadata"]["active_shape_mask"][0] = 1
    with pytest.raises(ValueError, match="fingerprint"):
        moving.replay_moving_v309(trace)
    trace["prefix"][0]["metadata"]["active_shape_mask"][0] = True
    trace["prefix"][0]["birth"]["selected"] = "position:+3"
    trace.pop("fingerprint")
    trace["fingerprint"] = stable_hash_v294(trace)
    with pytest.raises(ValueError, match="replay"):
        moving.replay_moving_v309(trace)


@pytest.mark.parametrize("args", [
    ("bad", "fixed", "two", 1), ("central", "bad", "two", 1),
    ("central", "fixed", "bad", 1), ("central", "fixed", "early", True),
    ("central", "fixed", "delayed", 0),
])
def test_invalid_experiment_identity_and_mesh(args):
    with pytest.raises(ValueError):
        moving.moving_run_v309(*args)
