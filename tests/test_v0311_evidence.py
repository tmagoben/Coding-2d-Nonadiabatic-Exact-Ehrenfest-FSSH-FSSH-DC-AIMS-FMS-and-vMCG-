"""Rescore physical endpoints, check transfer and reject tampered receipts."""
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v311_benchmark import (
    COMPONENTS, CONTRASTS, CONTROL_HASH, SCHEMA, audit_births_v311,
)
from gaussian_dynamics.v311_births import JOBS, PLANS


@pytest.fixture(scope="module")
def evidence():
    root = Path(__file__).resolve().parents[1] / "results"
    prior = json.loads((root / "v0310_matched_soc_evidence.json").read_text())["rows"]
    result = json.loads((root / "v0311_birth_order_evidence.json").read_text())
    return result, prior


def _reseal(row):
    row.pop("fingerprint")
    row["fingerprint"] = stable_hash_v294(row)


def test_compact_report_recomputes(evidence):
    result, prior = evidence
    assert result["schema"] == SCHEMA and len(result["rows"]) == len(JOBS) == 60
    assert result["control_rows_hash"] == CONTROL_HASH
    assert sum(r["diagnostics"]["microsteps"] for r in result["rows"]) == 13300
    assert not any(result[k] for k in ("training_eligible", "dataset_certified", "continuum_certified"))
    data, gates = audit_births_v311(result["rows"], prior)
    assert gates == result["gates"] and result["passed"] is False
    # Retain the control misses and identify the one partial intervention
    # that passes on the FD grid but misses the independent sine threshold.
    failures = {f"{case}/{design}/{arm}:references" for case in ("central", "displaced")
                for design in ("delayed", "swap_delayed", "closer_delayed") for arm in ("parent", "child")}
    failures.add("displaced/advance_one/parent:references")
    assert {k for k, ok in gates.items() if not ok} == failures
    for case, measured in data.items():
        archived = result["measurements"][case]
        for key, checks in measured["checks"].items():
            saved = archived["checks"][key]
            np.testing.assert_allclose(checks["gauge_errors"], saved["gauge_errors"], atol=1e-11, rtol=0)
            assert checks["observed_orders"] == pytest.approx(saved["observed_orders"], abs=1e-4, rel=0)
            for frame, diffs in checks["timestep_differences"].items():
                np.testing.assert_allclose(diffs, saved["timestep_differences"][frame], atol=1e-11, rtol=0)
        assert len(measured["arrivals"]) == 12
        for key, event in measured["arrivals"].items():
            assert event["transfer"] == pytest.approx(archived["arrivals"][key]["transfer"], abs=1e-12)
            assert event["balance"] < 1e-17
            assert event["before"]["rank"] == 2 and event["after"]["rank"] == 3
            assert event["before"]["total"] == pytest.approx(event["after"]["total"], abs=1e-12)
            assert event["before"]["floor"] > event["after"]["floor"]
            assert event["before"]["in_span"] < event["after"]["in_span"]
        for job, cells in measured["endpoints"].items():
            assert len(cells) == len(PLANS)+2
            for name, arms in cells.items():
                for arm, values in arms.items():
                    saved = archived["endpoints"][job][name][arm]
                    for metric in ("grid_error", "sine_error", "triplet_error", "norm_squared"):
                        assert values[metric] == pytest.approx(saved[metric], abs=1e-11, rel=0)
                    for ref, part in values["components"].items():
                        assert part["rank"] == 7 and part["closure"] < 1e-17
                        for k in COMPONENTS:
                            assert part[k] == pytest.approx(saved["components"][ref][k], abs=1e-11, rel=0)
            assert cells["closer_early"]["child"]["grid_error"] < cells["early"]["child"]["grid_error"]
            for key, (a, b) in CONTRASTS.items():
                for arm, grids in measured["effects"][job][key].items():
                    for ref, change in grids.items():
                        saved = archived["effects"][job][key][arm][ref]
                        assert change == pytest.approx(saved, abs=1e-14, rel=0)
                        assert abs(change["total"]-change["floor"]-change["in_span"]) < 1e-17
                        metric = ref+"_error"
                        assert change["total"] == pytest.approx(
                            cells[b][arm][metric]**2 - cells[a][arm][metric]**2, abs=1e-17)


def test_reject_unbound_inputs(evidence):
    result, prior = evidence
    rows = deepcopy(result["rows"])
    with pytest.raises(ValueError, match="control rows"):
        audit_births_v311(rows, prior[::-1])
    with pytest.raises(ValueError, match="incomplete"):
        audit_births_v311(rows[:-1], prior)
    rows[0]["arrival"]["after"]["coefficients_real"][-1][1] = .001
    with pytest.raises(ValueError, match="integrity"):
        audit_births_v311(rows, prior)
    _reseal(rows[0])
    with pytest.raises(ValueError, match="zero-amplitude"):
        audit_births_v311(rows, prior)


def test_resealed_wrong_slot_or_rank_suppresses_inference(evidence):
    result, prior = evidence
    rows = deepcopy(result["rows"])
    rows[0]["births"][1]["winner"]["slot"] = "momentum:-3"
    rows[1]["activation"]["trial_metric_rank"] = 62
    for row in rows[:2]:
        _reseal(row)
    data, gates = audit_births_v311(rows, prior)
    assert not gates["central/swap_early:matched_history"]
    assert data["central"]["checks"]["swap_early/child"]["observed_orders"]["fixed"] is None
    assert data["central"]["effects"] is None and data["displaced"]["effects"] is not None


def test_resealed_spinor_change_cannot_reuse_a_good_score(evidence):
    result, prior = evidence
    rows = deepcopy(result["rows"])
    rows[0]["arms"]["child"]["state"]["coefficients_real"][0][0] += .01
    _reseal(rows[0])
    data, gates = audit_births_v311(rows, prior)
    assert not gates["central/swap_early/child:physical_gauge"]
    assert not gates["central/swap_early/child:projection"]
    assert not gates["central/swap_early/child:references"]
    assert data["central"]["effects"] is None
