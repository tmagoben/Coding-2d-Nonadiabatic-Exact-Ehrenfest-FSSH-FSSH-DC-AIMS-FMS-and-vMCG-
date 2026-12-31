"""Physical, decision and work regressions on independent and inherited launches."""
from copy import deepcopy
import json
from pathlib import Path

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v312_controls import control_scores_v312
from gaussian_dynamics.v315_analysis import first_comparison_v315
from gaussian_dynamics.v315_benchmark import (ARCHIVED, SCHEMA, report_v315, run_v315_campaign,
                                               verify_traces_v315)
from gaussian_dynamics.v315_margin import ARMS, CUTOFF, JOBS, SELECTIVE
from gaussian_dynamics.v315_receipts import margin_history_v315


@pytest.fixture(scope="module")
def evidence():
    root = Path(__file__).resolve().parents[1] / "results"
    report, *prior = (json.loads((root / f"{version}_evidence.json").read_text()) for version in (
        "v0315_margin", "v0314_horizon", "v0313_joint", "v0312_residual_clock"))
    return report, [a["rows"] for a in prior]


def _row(evidence, case="moderate", arm=SELECTIVE):
    return deepcopy(evidence[0]["rows"][JOBS.index((case, "fixed", arm, 5))])


def test_rescore_rebuilds_physics_and_work(evidence):
    stored, prior = evidence
    actual = report_v315(stored["rows"], *prior)
    assert actual["passed"] and all(actual["gates"].values()) and actual["gates"] == stored["gates"]
    assert actual["schema"] == stored["schema"] == SCHEMA
    assert len(stored["rows"]) == len(JOBS) == 84 and stored["archived_paths"] == len(ARCHIVED) == 96
    assert actual["packet_cap"] == 7 and actual["moving_shapes"] == 1
    assert not actual["training_eligible"] and not actual["continuum_certified"]
    assert actual["holdouts"] == ["moderate", "fast"] and actual["cutoff"] == CUTOFF
    assert actual["work"] == stored["work"] and actual["calibration"] == stored["calibration"]
    work = actual["work"]["all"]
    assert work[SELECTIVE] == dict(paths=36, births=216, forecast_count=24, overrides=12,
                                    live_steps=6720, preview_steps=3360, total_steps=10080)
    assert work["long_first"]["total_steps"] == 15960 and work["horizon"]["total_steps"] == 11760
    for case, result in actual["measurements"].items():
        old = stored["measurements"][case]
        assert result["decisions"] == old["decisions"]
        assert result["first_comparison"] == old["first_comparison"]
        assert [test["nodes"] for test in result["refined_sine"]] == [575, 1151]
        for mesh, cells in result["endpoints"].items():
            first = result["first_comparison"][mesh]
            assert first["switches"] == {"moderate": [25], "fast": [26], "reverse": [26]}.get(case, [])
            assert first["missed"] == (case == "fast")
            for name in ARMS:
                d = result["decisions"][mesh][name]
                assert d["packet_time"] == pytest.approx(.498)
                assert d["birth_times"] == [0., .001, .003, .007, .017, .034]
                assert d["live_steps"] == 16*int(mesh.split("-")[1])
                assert d["candidates"] == 57 and d["total_steps"] == d["live_steps"] + d["preview_steps"]
                v = cells[name]["parent"]
                for k in ("grid_error", "sine_error", "triplet_error", "norm_squared"):
                    assert v[k] == pytest.approx(old["endpoints"][mesh][name]["parent"][k], abs=1e-11, rel=0)
                assert all(p["rank"] == 7 and p["closure"] < 1e-17 for p in v["components"].values())
            effects = result["relative_reductions"][mesh]
            for base, change in effects.items():
                assert change["same_times"] and change["packet_time_change"] == 0.
                for k in ("grid_error", "sine_error"):
                    assert change[k] == pytest.approx(1-cells[SELECTIVE]["parent"][k]/cells[base]["parent"][k])
            assert effects["long_first"]["same_slots"] == (case != "fast")
            if case == "fast":
                assert effects["long_first"]["grid_error"] < -.005 and effects["joint"]["same_slots"]
            elif case in ("moderate", "reverse"):
                assert effects["joint"]["grid_error"] > .002 and effects["long_first"]["grid_error"] == 0


@pytest.mark.parametrize("change", ["omit", "extra", "wrong_tick", "swapped", "winner", "cutoff",
                                     "incomplete", "unused_action", "rank", "clock", "activation"])
def test_history_rejects_inconsistent_records(evidence, change):
    row = _row(evidence)
    assert margin_history_v315(row) is not None
    forecast, = row["forecasts"]
    loser = next(b for b in forecast["branches"] if b["slot"] != forecast["selected"])
    if change == "omit":
        row["forecasts"] = []
    elif change == "extra":
        row["forecasts"].append(forecast)
    elif change == "wrong_tick":
        forecast["tick"] = 1
    elif change == "swapped":
        forecast["branches"].reverse()
    elif change == "winner":
        forecast["selected"] = loser["slot"]
    elif change == "cutoff":
        row["cutoff"] *= 2
    elif change == "incomplete":
        loser["defects"].pop()
    elif change == "unused_action":
        loser["action"] *= 1.01
    elif change == "rank":
        row["attempts"][0]["attempt"]["trials"][0]["rank"] -= 1
    elif change == "clock":
        row["increments"][0] = 0
    else:
        row["activation"]["activated"] = True
    assert margin_history_v315(row) is None


def test_skipped_forecasts_must_be_explicit_and_empty(evidence):
    row = _row(evidence, "fast")
    assert row["forecasts"] == [] and margin_history_v315(row) is not None
    del row["forecasts"]
    assert margin_history_v315(row) is None
    row["forecasts"] = _row(evidence, "fast", "long_first")["forecasts"][:1]
    assert margin_history_v315(row) is None


def test_compare_entire_initial_search_even_outside_shortlist(evidence):
    rows = {arm: _row(evidence, arm=arm) for arm in ARMS}
    assert first_comparison_v315(rows)["consistent"]
    row = rows["joint"]
    trial = row["attempts"][0]["attempt"]["trials"][-1]
    trial["predicted_gain"] *= 1+1e-7
    row.pop("fingerprint")
    row["fingerprint"] = stable_hash_v294(row)
    assert margin_history_v315(row) is not None
    assert not first_comparison_v315(rows)["consistent"]


def test_early_archive_and_trace_failures(evidence, tmp_path):
    _, (a, b, c) = evidence
    with pytest.raises(ValueError, match="unordered"):
        run_v315_campaign(a[:-1], b, c, trace_directory=tmp_path / "traces")
    assert not (tmp_path / "traces").exists()
    with pytest.raises(ValueError, match="failed"):
        verify_traces_v315(dict(schema=SCHEMA, passed=False), tmp_path)


def test_historical_eight_packet_comparison(evidence):
    """Compare only where an eight-packet unpruned reference exists."""
    root = Path(__file__).resolve().parents[1] / "results"
    old = control_scores_v312(*(json.loads((root / f"{version}_evidence.json").read_text())["rows"]
                               for version in ("v0309_moving_soc", "v0311_birth_order")))
    assert len(old) == 12
    for (case, frame, n), cells in old.items():
        now = evidence[0]["measurements"][case]["endpoints"][f"{frame}-{n}"][SELECTIVE]["parent"]
        eight = cells["eight"]["parent"]
        assert .62 < 1-now["grid_error"]/eight["grid_error"] < .64
        assert .07 < 1-now["sine_error"]/eight["sine_error"] < .15


def test_resealed_missing_preview_suppresses_comparisons(evidence):
    stored, prior = evidence
    rows = list(stored["rows"])
    changed = _row(evidence)
    changed["forecasts"] = []
    changed.pop("fingerprint")
    changed["fingerprint"] = stable_hash_v294(changed)
    rows[JOBS.index(("moderate", "fixed", SELECTIVE, 5))] = changed
    report = report_v315(rows, *prior)
    assert not report["passed"] and not report["gates"]["moderate/selective:matched_history"]
    assert report["work"] is None
    assert all(v["relative_reductions"] is None for v in report["measurements"].values())
