"""Independent checks of the archived clocks, rank, physical fields and comparisons."""
from copy import deepcopy
import json
from pathlib import Path

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v312_benchmark import SCHEMA, _clock_history, audit_clock_v312
from gaussian_dynamics.v312_clock import JOBS, ORIGINAL_JOBS, ORIGINAL_POLICIES
from gaussian_dynamics.v312_controls import V309_ROWS_HASH, V311_ROWS_HASH


@pytest.fixture(scope="module")
def evidence():
    root = Path(__file__).resolve().parents[1] / "results"
    report, old, prior = [json.loads((root / name).read_text()) for name in (
        "v0312_residual_clock_evidence.json", "v0309_moving_soc_evidence.json",
        "v0311_birth_order_evidence.json")]
    return report, old["rows"], prior["rows"]


def test_clock_campaign(evidence):
    report, old, prior = evidence
    assert report["schema"] == SCHEMA and report["packet_cap"] == 7
    assert report["control_hashes"] == {"v309": V309_ROWS_HASH, "v311": V311_ROWS_HASH}
    assert not any(report[k] for k in ("training_eligible", "dataset_certified", "continuum_certified"))
    rows = report["rows"]
    assert len(rows) == len(JOBS + ORIGINAL_JOBS) == 84
    assert sum(len(r["arms"]) for r in rows) == 132
    assert sum(r["diagnostics"]["microsteps"] for r in rows) == 17360
    for r in rows:
        assert not r["vetoes"] and r["replayed"]
        assert len(r["births"]) == 6 and r["births"][0]["time"] == 0.
        assert r["births"][-1]["winner"]["rank"] == 60
        trial = r["activation"]
        if r["timing"] in ORIGINAL_POLICIES:
            assert not trial["activated"] and trial["reason"] == "incomplete_active_metric"
            assert trial["trial_metric_rank"] < 64 and set(r["arms"]) == {"parent"}
        else:
            assert trial["activated"] and trial["trial_metric_rank"] == 64
            assert set(r["arms"]) == {"parent", "child"}

    data, gates = audit_clock_v312(rows, old, prior)
    assert gates == report["gates"] and report["passed"] and all(gates.values())
    for case, result in data.items():
        saved = report["measurements"][case]
        assert result["clocks"] == saved["clocks"]
        assert result["control_packet_time"]["eight"] == pytest.approx(.535)
        assert result["control_packet_time"]["closer_early"] == pytest.approx(.485)
        for mesh, cells in result["endpoints"].items():
            clocks = result["clocks"][mesh]
            assert clocks["adaptive"]["birth_times"] == [0., .002, .005, .009, .013, .018]
            assert clocks["original_residual"]["birth_times"] == [0., .001, .003, .007, .017, .034]
            for name, clock in clocks.items():
                assert clock["packet_time"] == pytest.approx(7*.08-sum(clock["birth_times"]))
                if name in report["thresholds"]:
                    assert clock["min_threshold_margin"] > 0
            for name, arms in cells.items():
                for arm, values in arms.items():
                    archived = saved["endpoints"][mesh][name][arm]
                    for k in ("grid_error", "sine_error", "norm_squared", "triplet_error"):
                        assert values[k] == pytest.approx(archived[k], abs=1e-11, rel=0)
                    for ref, parts in values["components"].items():
                        assert parts["rank"] == 7 and parts["closure"] < 1e-17
                        assert parts["total"] == pytest.approx(values[ref+"_error"], abs=1e-12, rel=0)
            controls = result["controls"][mesh]
            assert len(controls) == 6 and set(controls["eight"]) == {"parent"}
            reductions = result["relative_reductions"][mesh]
            for name, arms in reductions.items():
                for arm, comparisons in arms.items():
                    for target, effects in comparisons.items():
                        if target == "eight_parent":
                            base = controls["eight"]["parent"]
                        elif target in controls:
                            base = controls[target][arm]
                        else:
                            base = cells[target][arm]
                        for k, value in effects.items():
                            assert value == pytest.approx(1.-cells[name][arm][k]/base[k], abs=1e-12)
                            saved_value = saved["relative_reductions"][mesh][name][arm][target][k]
                            assert value == pytest.approx(saved_value, abs=1e-7, rel=0)
            assert 0.05 < reductions["adaptive"]["child"]["closer_early"]["grid_error"] < .07
            assert abs(reductions["adaptive"]["child"]["uniform"]["grid_error"]) < .002
            assert reductions["original_residual"]["parent"]["eight_parent"]["grid_error"] > .60


def test_invalid_trigger_veto_or_activation(evidence):
    report = evidence[0]
    row = report["rows"][0]
    assert _clock_history([row], 2e-5)
    for field, bad in [("epsilon", 1e-5), ("vetoes", [2]), ("vetoes", [50]),
                       ("increments", [0.]*65), ("increments", [-1.]*65)]:
        assert not _clock_history([dict(row, **{field: bad})], 2e-5)
    altered = deepcopy(row)
    altered["arms"]["child"]["mask"][1] = False
    assert not _clock_history([altered], 2e-5)


def test_resealed_early_crossing_and_wrong_rank_withhold_comparisons(evidence):
    report, old, prior = evidence
    rows = deepcopy(report["rows"])
    rows[0]["increments"][0] = 3e-5
    rows[1]["births"][-1]["winner"]["rank"] = 59
    for row in rows[:2]:
        row.pop("fingerprint")
        row["fingerprint"] = stable_hash_v294(row)
    data, gates = audit_clock_v312(rows, old, prior)
    assert not gates["central/adaptive:matched_history"]
    assert data["central"]["checks"]["adaptive/parent"]["observed_orders"]["fixed"] is None
    assert data["central"]["relative_reductions"] is None
    assert data["displaced"]["relative_reductions"] is not None
