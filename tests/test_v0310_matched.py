"""Factor separation, replay, numerical checks and negative controls."""
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest

from gaussian_dynamics import v310_matched as matched
from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v309_moving import _grow, _model
from gaussian_dynamics.v310_benchmark import (
    SCHEMA, _contrasts, _lifecycle, _solver, audit_matched_v310, run_v310_campaign,
)


@pytest.fixture(scope="module")
def evidence():
    path = Path(__file__).resolve().parents[1] / "results/v0310_matched_soc_evidence.json"
    return json.loads(path.read_text())


def _reseal(item):
    item.pop("fingerprint")
    item["fingerprint"] = stable_hash_v294(item)


def test_prescribed_birth_does_not_fall_back_to_optimizer():
    state, bridge = _model("central", "fixed")
    _, natural = _grow(state, bridge, [True], set())
    assert natural["selected"] == "momentum:+1"
    chosen = next(t["slot"] for t in natural["trials"] if t["reason"] == "not_selected")
    _, controlled = _grow(state, bridge, [True], set(), required_slot=chosen)
    assert controlled["selected"] == chosen
    assert len(controlled["trials"]) == 12
    unchanged, blocked = _grow(state, bridge, [True], {chosen}, required_slot=chosen)
    assert blocked["selected"] is None and unchanged is state


def test_birth_failure_aborts_matched_comparison(monkeypatch):
    monkeypatch.setattr(matched, "_grow", lambda s, *a, **kw: (s, dict(selected=None, trials=[])))
    with pytest.raises(ValueError, match="unmatched birth"):
        matched.matched_run_v310("central", "fixed", "early", 5)


@pytest.mark.parametrize("args", [
    ("unknown", "fixed", "early", 5), ("central", "bad", "early", 5),
    ("central", "fixed", "two", 5), ("central", "fixed", "early", True),
    ("central", "moving", "delayed", 0),
])
def test_invalid_identity(args):
    with pytest.raises(ValueError):
        matched.matched_run_v310(*args)


def test_fail_closed_on_existing_traces_or_bad_workers(tmp_path):
    with pytest.raises(ValueError, match="workers"):
        run_v310_campaign(workers=True)
    (tmp_path/"preserve").touch()
    with pytest.raises(ValueError, match="empty"):
        run_v310_campaign(trace_directory=tmp_path)


def test_signed_interaction():
    cells = dict(early=dict(parent=dict(e=6), child=dict(e=2)),
                 delayed=dict(parent=dict(e=7), child=dict(e=5)))
    assert _contrasts(cells, "e") == dict(early_minus_delayed=dict(parent=-1, child=-3),
                                         child_minus_parent=dict(early=-4, delayed=-2), interaction=-2)


def test_all_rows_have_same_budget_and_actual_motion(evidence):
    assert evidence["schema"] == SCHEMA and evidence["packet_count"] == 7
    assert len(evidence["rows"]) == len(matched.JOBS) == 24
    assert sum(r["diagnostics"]["microsteps"] for r in evidence["rows"]) == 5320
    assert not any(evidence[k] for k in ("continuum_certified", "dataset_certified", "training_eligible"))
    for r in evidence["rows"]:
        assert _lifecycle(r) and _solver(r)
        assert r["fork"]["time_au"] == .065
        expected = [0., .005, .01, .015, .02, .025] if r["timing"] == "early" else [0., .04, .045, .05, .055, .06]
        assert [b["time"] for b in r["births"]] == expected
        assert [b["winner"]["slot"] for b in r["births"]] == evidence["slots"]
        assert r["arms"]["parent"]["state"]["q"][1] == r["fork"]["q"][1]
        assert abs(r["arms"]["child"]["state"]["q"][1][0] - r["fork"]["q"][1][0]) > 1e-5


def test_resealed_mask_mismatch_suppresses_contrasts_and_order(evidence):
    rows = deepcopy(evidence["rows"])
    rows[0]["arms"]["child"]["mask"][1] = False
    _reseal(rows[0])
    data, gates = audit_matched_v310(rows)
    assert not gates["central/early:matched_history"]
    assert data["central"]["contrasts"] is None
    assert data["central"]["checks"]["early/child"]["observed_orders"]["fixed"] is None


def test_budget_rank_and_activation_are_audited(evidence):
    original = evidence["rows"][0]
    for key, value in [("rank", 59), ("condition", 5.1e9), ("basis_condition", 1e6),
                       ("block_rank", 7), ("slot", "momentum:+1"), ("measured_gain", 1.)]:
        row = deepcopy(original)
        row["births"][-1]["winner"][key] = value
        assert not _lifecycle(row)
    for key, value in [("activated", False), ("trial_metric_rank", 62), ("projected_shape_rank", 3),
                       ("shape_velocity_amplification", 101.), ("packet_id", "g000002")]:
        row = deepcopy(original)
        row["activation"][key] = value
        assert not _lifecycle(row)
    row = deepcopy(original)
    row["births"].pop()
    assert not _lifecycle(row)
    for key in original["diagnostics"]:
        row = deepcopy(original)
        row["diagnostics"][key] = 1e12
        assert not _solver(row)


def test_incomplete_or_changed_evidence(evidence):
    rows = deepcopy(evidence["rows"])
    with pytest.raises(ValueError, match="incomplete"):
        audit_matched_v310(rows[:-1])
    rows[0]["replayed"] = False
    with pytest.raises(ValueError, match="integrity"):
        audit_matched_v310(rows)
    rows[0]["arms"]["parent"]["state"]["coefficients_real"][0][0] += .01
    _reseal(rows[0])
    _, gates = audit_matched_v310(rows)
    assert not gates["full_replay"] and not gates["central/early/parent:physical_gauge"]
    assert not gates["central/early/parent:references"]


def test_real_fork_and_replay_reject_resealed_unselected_trial(tmp_path):
    from gaussian_dynamics.v310_benchmark import _job
    row = _job(("central", "fixed", "delayed", 5), tmp_path)
    trace = json.loads(next(tmp_path.glob("*.json")).read_text())
    assert row["replayed"] and _lifecycle(row) and _solver(row)
    assert row["trace_fingerprint"] == trace["fingerprint"]
    for arm, branch in trace["tails"].items():
        start = branch["path"][0]["propagations"][0]
        assert start["before"] == trace["prefix"][-1]["after"]
        assert start["midpoint_metric_rank"] == (60 if arm == "parent" else 64)
    unselected = next(r for r in trace["prefix"][0]["birth"]["trials"] if r["reason"] == "not_selected")
    unselected["reason"] = "metric_rejected"
    with pytest.raises(ValueError, match="fingerprint"):
        matched.replay_matched_v310(trace)
    _reseal(trace)
    with pytest.raises(ValueError, match="replay"):
        matched.replay_matched_v310(trace)


def test_reconstruct_every_physical_result_and_retain_negative_findings(evidence):
    data, gates = audit_matched_v310(evidence["rows"])
    assert evidence["gates"] == gates
    assert evidence["passed"] is False
    assert {k for k, ok in gates.items() if not ok} == {
        f"{case}/delayed/{arm}:references" for case in ("central", "displaced") for arm in matched.ARMS
    }
    for case, measured in data.items():
        stored = evidence["measurements"][case]
        for key, check in measured["checks"].items():
            saved = stored["checks"][key]
            np.testing.assert_allclose(check["gauge_errors"], saved["gauge_errors"], atol=1e-11, rtol=0)
            assert check["observed_orders"] == pytest.approx(saved["observed_orders"], abs=1e-4, rel=0)
            for frame, diffs in check["timestep_differences"].items():
                np.testing.assert_allclose(diffs, saved["timestep_differences"][frame], atol=1e-11, rtol=0)
        for job, cells in measured["endpoints"].items():
            for timing, arms in cells.items():
                for arm, endpoint in arms.items():
                    assert endpoint == pytest.approx(stored["endpoints"][job][timing][arm], abs=1e-11, rel=0)
                    for ref in ("grid_error", "sine_error"):
                        assert (endpoint[ref] < 5e-4) == (timing == "early")
                    assert endpoint["triplet_error"] < 1e-5 and abs(endpoint["norm_squared"]-1) < 2e-6
            for ref, effects in measured["contrasts"][job].items():
                saved = stored["contrasts"][job][ref]
                for key in ("early_minus_delayed", "child_minus_parent"):
                    assert effects[key] == pytest.approx(saved[key], abs=1e-11, rel=0)
                    assert max(effects[key].values()) < 0
                assert effects["interaction"] == pytest.approx(saved["interaction"], abs=1e-11, rel=0)
                diff = effects["early_minus_delayed"]
                assert effects["interaction"] == pytest.approx(diff["child"]-diff["parent"], abs=1e-15)
