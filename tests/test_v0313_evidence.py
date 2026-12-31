"""Offline replay declarations, physical rescoring and independent policy controls."""
from copy import deepcopy
import json
from pathlib import Path

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v313_archive import V312_ROWS_HASH
from gaussian_dynamics.v313_benchmark import CONTRASTS, SCHEMA, _history, audit_joint_v313
from gaussian_dynamics.v313_joint import HOLDOUTS, INITIAL, JOBS, PLANS
from gaussian_dynamics.v313_examples import write_candidate_audit_v313


@pytest.fixture(scope="module")
def evidence():
    root = Path(__file__).resolve().parents[1] / "results"
    report = json.loads((root / "v0313_joint_evidence.json").read_text())
    prior = json.loads((root / "v0312_residual_clock_evidence.json").read_text())
    return report, prior["rows"]


def test_reproduce_matched_physical_evidence(evidence):
    report, prior = evidence
    rows = report["rows"]
    assert report["schema"] == SCHEMA and report["v312_rows_hash"] == V312_ROWS_HASH
    assert report["packet_cap"] == 7 and report["moving_shapes"] == 1
    assert len(rows) == len(JOBS) == 96
    assert report["initial"] == {k: list(v) for k, v in INITIAL.items()}
    assert set(report["holdouts"]) == set(HOLDOUTS) == {"reverse", "incident"}
    assert not any(report[k] for k in ("training_eligible", "dataset_certified", "continuum_certified"))
    assert sum(r["diagnostics"]["microsteps"] for r in rows) == 17920
    assert sum(len(s["attempt"]["trials"]) for r in rows for s in r["attempts"]) == 5472
    data, gates = audit_joint_v313(rows, prior)
    assert report["passed"] and gates == report["gates"] and all(gates.values())
    for case, result in data.items():
        archived = report["measurements"][case]
        assert len(result["endpoints"]) == 6 and result["decisions"] == archived["decisions"]
        assert result["candidate_gauge_gaps"] == archived["candidate_gauge_gaps"]
        for mesh, cells in result["endpoints"].items():
            assert set(cells) == set(PLANS)
            for name, arm in cells.items():
                assert set(arm) == {"parent"}
                v = arm["parent"]
                target = archived["endpoints"][mesh][name]["parent"]
                for k in ("grid_error", "sine_error", "norm_squared", "triplet_error"):
                    assert v[k] == pytest.approx(target[k], abs=1e-11, rel=0)
                for ref, part in v["components"].items():
                    assert part["rank"] == 7 and part["closure"] < 1e-17
                    assert part["total"] == pytest.approx(v[ref+"_error"], abs=1e-12, rel=0)
                d = result["decisions"][mesh][name]
                assert len(set(d["slots"])) == 6 and d["candidates"] == 57
                assert d["packet_time"] == pytest.approx(.498)
                assert d["birth_times"] == ([0., .001, .003, .007, .017, .034] if PLANS[name][0]
                                             else [0., .004, .008, .012, .017, .021])
            effects = result["relative_reductions"][mesh]
            for key, (base, target) in CONTRASTS.items():
                for k in ("grid_error", "sine_error"):
                    expected = 1. - cells[target]["parent"][k]/cells[base]["parent"][k]
                    assert effects[key][k] == pytest.approx(expected, abs=1e-12)
                    assert effects[key][k] == pytest.approx(
                        archived["relative_reductions"][mesh][key][k], abs=1e-7, rel=0)
            direct = effects["selection_residual"]
            assert direct["same_times"]
            if case == "reverse":
                assert not direct["same_slots"] and -.004 < direct["grid_error"] < -.003
                assert direct["sine_error"] < 0
            else:
                assert direct["same_slots"] and direct["grid_error"] == 0
            assert .54 < effects["both"]["grid_error"] < .56


def test_reject_unbound_rows_and_damaged_attempts(evidence, tmp_path):
    report, prior = evidence
    rows = deepcopy(report["rows"])
    with pytest.raises(ValueError, match="unordered"):
        audit_joint_v313(rows[::-1], prior)
    row = rows[JOBS.index(("reverse", "fixed", "joint", 5))]
    for field, changed in [("initial", [.4, .55]), ("epsilon", 1e-5), ("increments", [0.]*65),
                           ("vetoes", [12]), ("attempts", row["attempts"][:-1])]:
        assert _history(dict(row, **{field: changed}), PLANS["joint"]) is None
    row["attempts"][0]["attempt"]["trials"].pop()
    with pytest.raises(ValueError, match="integrity"):
        audit_joint_v313(rows, prior)
    with pytest.raises(ValueError, match="failed"):
        write_candidate_audit_v313(dict(report, passed=False), tmp_path, tmp_path / "invalid.jsonl")


def test_paired_policies_use_identical_solve_tolerances(evidence):
    report, _ = evidence
    for row in report["rows"]:
        cfg = row["midpoint_settings"]
        expected = (1e-12, 1e-11) if row["case"] in HOLDOUTS else (2e-10, 2e-9)
        assert (cfg["absolute_tolerance"], cfg["relative_tolerance"]) == expected
        changed = dict(cfg, absolute_tolerance=1e-5)
        assert _history(dict(row, midpoint_settings=changed), PLANS[row["timing"]]) is None


def test_resealed_bad_gains_and_rank_fail_closed(evidence):
    report, prior = evidence
    rows = deepcopy(report["rows"])
    reverse = rows[JOBS.index(("reverse", "fixed", "joint", 5))]
    # Now the chosen candidate is admissible but a different one scores higher.
    altered = reverse["attempts"][0]["attempt"]["trials"][1]
    altered["measured_gain"] = altered["predicted_gain"] = 4.05e-4
    incident = rows[JOBS.index(("incident", "moving", "ranked", 10))]
    incident["births"][-1]["winner"]["rank"] -= 1
    for row in (reverse, incident):
        row.pop("fingerprint")
        row["fingerprint"] = stable_hash_v294(row)
    data, gates = audit_joint_v313(rows, prior)
    assert not gates["reverse/joint:matched_history"] and not gates["reverse/joint:candidate_gauge"]
    assert not gates["incident/ranked:matched_history"]
    assert data["reverse"]["checks"]["joint/parent"]["observed_orders"]["fixed"] is None
    assert data["reverse"]["relative_reductions"] is data["incident"]["relative_reductions"] is None
    assert data["central"]["relative_reductions"] is not None
