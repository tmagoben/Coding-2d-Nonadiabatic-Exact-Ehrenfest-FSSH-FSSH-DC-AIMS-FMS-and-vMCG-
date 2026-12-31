"""Audit pre-decision observations without propagating a trajectory."""
import json

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v313_candidates import SLOTS
from gaussian_dynamics.v313_examples import candidate_examples_v313
from gaussian_dynamics.v313_joint import INITIAL, TRACE_SCHEMA


def _trace(case="reverse", frame="fixed", timing="joint", n=5):
    q, p = INITIAL[case]
    parent = dict(q=[[q], [q]], p=[[p], [p+2]], width_matrices=[[[4.]]], chirp_matrices=[[[.1]]])
    trials = [dict(slot=slot, reason="metric_rejected") for slot in SLOTS]
    for trial, reason, gain in zip(trials[:2], ("not_selected", "admitted"), (1e-6, 2e-6)):
        trial.update(reason=reason, rank=20, dimension=20, condition=50., block_rank=8,
                     basis_condition=4., predicted_gain=gain, measured_gain=gain,
                     state_loss=0., energy_jump_hartree=0.)
    birth = dict(selected="momentum:+1", trials=trials)
    veto = dict(selected=None, trials=[dict(slot=s, reason="metric_rejected")
                                       for s in SLOTS if s != birth["selected"]])
    prefix = [dict(birth=birth, after=parent),
              dict(veto=veto, propagations=[dict(after=parent)], after={})]
    trace = dict(schema=TRACE_SCHEMA, case=case, frame=frame, timing=timing, substeps=n,
                 initial=[q, p], prefix=prefix)
    return dict(trace, fingerprint=stable_hash_v294(trace))


def test_all_trials_with_only_pre_decision_geometry():
    rows = list(candidate_examples_v313(_trace()))
    assert len(rows) == 12+11 and json.loads(json.dumps(rows, allow_nan=False)) == rows
    assert all(r["training_eligible"] is False and r["metadata"]["split"] == "test_only" for r in rows)
    assert rows[0]["labels"]["eligible"] and not rows[0]["labels"]["selected"]
    assert rows[1]["labels"]["selected"] and rows[1]["labels"]["predicted_gain"] == 2e-6
    assert not rows[2]["labels"]["eligible"] and rows[2]["labels"]["measured_gain"] is None
    # Including the newborn in its own features would make this distance zero.
    assert rows[1]["features"] == pytest.approx(dict(
        packet_count=1, parent_width=4., parent_chirp=.1, scaled_dq_squared=0.,
        scaled_dp_squared=1., dq_dot_p=0., dp_dot_p_over_width=-.275, nearest_scaled_distance=1.))
    second = next(r for r in rows[12:] if r["metadata"]["slot"] == "momentum:+2")
    assert second["features"]["packet_count"] == 2
    assert second["features"]["nearest_scaled_distance"] == pytest.approx(1.)
    assert not any(r["labels"]["selected"] for r in rows[12:])


def test_launch_group_crosses_gauges_policies_and_meshes():
    fixed = next(candidate_examples_v313(_trace()))
    moving = next(candidate_examples_v313(_trace("reverse", "moving", "original_uniform", 20)))
    other = next(candidate_examples_v313(_trace("central")))
    assert moving["features"] == fixed["features"]
    assert moving["metadata"]["trajectory_group_id"] == fixed["metadata"]["trajectory_group_id"]
    assert other["metadata"]["trajectory_group_id"] != fixed["metadata"]["trajectory_group_id"]
    assert other["metadata"]["split"] == "development" and not other["training_eligible"]


def test_relabelling_a_holdout_fails_even_when_resealed():
    trace = _trace()
    trace.update(case="central", initial=list(INITIAL["central"]))
    with pytest.raises(ValueError, match="fingerprint"):
        list(candidate_examples_v313(trace))
    trace.pop("fingerprint")
    with pytest.raises(ValueError, match="initial parent"):
        list(candidate_examples_v313(dict(trace, fingerprint=stable_hash_v294(trace))))


def test_prescribed_action_and_unconstrained_oracle_can_disagree():
    trace = _trace(timing="original_residual")
    trace.pop("fingerprint")
    first = trace["prefix"][0]["birth"]["trials"][0]
    first.update(predicted_gain=3.e-6, measured_gain=3.e-6)
    rows = list(candidate_examples_v313(dict(trace, fingerprint=stable_hash_v294(trace))))
    assert rows[0]["labels"]["oracle_best"] and not rows[0]["labels"]["selected"]
    assert rows[1]["labels"]["selected"] and not rows[1]["labels"]["oracle_best"]
    assert not any(r["labels"]["oracle_best"] for r in rows[12:])
