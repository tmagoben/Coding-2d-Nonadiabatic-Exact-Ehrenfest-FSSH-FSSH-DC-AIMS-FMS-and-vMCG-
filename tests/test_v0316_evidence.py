"""Physical and computational controls for the one-forecast experiment."""
from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v308_spatial import FRAMES
from gaussian_dynamics.v309_benchmark import LEVELS
from gaussian_dynamics.v314_horizon import LONG_FIRST, POLICY
from gaussian_dynamics.v315_margin import SELECTIVE
from gaussian_dynamics.v316_archive import ARCHIVED
from gaussian_dynamics.v316_benchmark import (SCHEMA, allocation_v316, report_v316,
                                               run_v316_campaign, verify_traces_v316)
from gaussian_dynamics.v316_first import ARMS, BASES, CASES, FIRST, HOLDOUTS, JOBS
from gaussian_dynamics.v316_receipts import first_history_v316


@pytest.fixture(scope="module")
def evidence():
    root = Path(__file__).resolve().parents[1] / "results"
    stored, *prior = [json.loads((root / f"{stem}_evidence.json").read_text()) for stem in (
        "v0316_first", "v0315_margin", "v0314_horizon", "v0313_joint", "v0312_residual_clock")]
    return stored, [d["rows"] for d in prior]


def _row(evidence, policy=FIRST):
    return deepcopy(evidence[0]["rows"][JOBS.index(("left", "fixed", policy, 5))])


def test_reconstruct_grid_and_matched_budget(evidence):
    stored, prior = evidence
    report = report_v316(stored["rows"], *prior)
    assert report["schema"] == stored["schema"] == SCHEMA
    assert report["passed"] and all(report["gates"].values()) and report["gates"] == stored["gates"]
    assert len(JOBS) == len(report["rows"]) == 108
    assert len(ARCHIVED) == report["archived_paths"] == 180
    assert set(JOBS + ARCHIVED) == set(product(CASES, FRAMES, ARMS, LEVELS))
    assert report["packet_cap"] == 7 and report["moving_shapes"] == 1
    assert not report["training_eligible"] and not report["continuum_certified"]
    assert report["holdouts"] == list(HOLDOUTS) and report["primary"] == FIRST
    assert report["work"] == stored["work"]
    for group, count in (("all", 8), ("inherited", 6), ("new", 2)):
        totals = report["work"][group]
        for name, steps in ((FIRST, 60), (POLICY, 60), (LONG_FIRST, 110), ("joint", 0)):
            v = totals[name]
            assert v["paths"] == 6*count and v["births"] == 36*count
            assert v["live_steps"] == 14*count*80 and v["preview_steps"] == 14*count*steps
            assert v["total_steps"] == 14*count*(80+steps)
    for case, result in report["measurements"].items():
        saved = stored["measurements"][case]
        for key in ("decisions", "first_comparison"):
            assert result[key] == saved[key]
        for mesh, pair in result["allocation"].items():
            original = saved["allocation"][mesh]
            assert pair["endpoint_gap"] == pytest.approx(original["endpoint_gap"], abs=1e-13, rel=0)
            assert dict(pair, endpoint_gap=original["endpoint_gap"]) == original
        assert [v["nodes"] for v in result["refined_sine"]] == [575, 1151]
        for mesh, cells in result["endpoints"].items():
            scale = int(mesh.split("-")[1])//5
            paths = result["decisions"][mesh]
            assert paths[FIRST]["preview_profile"] == [dict(tick=0, rank=20, steps=60*scale)]
            assert [p["rank"] for p in paths[POLICY]["preview_profile"]] == list(range(20, 61, 8))
            for policy in ARMS:
                d = paths[policy]
                assert d["birth_times"] == [0, .001, .003, .007, .017, .034]
                assert d["packet_time"] == pytest.approx(.498)
                assert d["preview_steps"] == sum(p["steps"] for p in d["preview_profile"])
                v = cells[policy]["parent"]
                for metric in ("grid_error", "sine_error", "triplet_error", "norm_squared"):
                    assert v[metric] == pytest.approx(saved["endpoints"][mesh][policy]["parent"][metric],
                                                     abs=1e-11, rel=0)
                assert all(p["rank"] == 7 and p["closure"] < 1e-17 for p in v["components"].values())
            effects = result["relative_reductions"][mesh]
            assert set(effects) == set(BASES)
            for name, e in effects.items():
                assert e["same_times"] and e["packet_time_change"] == 0
                for metric in ("grid_error", "sine_error"):
                    assert e[metric] == pytest.approx(1-cells[FIRST]["parent"][metric]/cells[name]["parent"][metric])
            assert effects[POLICY]["total_step_reduction"] == 0
            assert effects[LONG_FIRST]["total_step_reduction"] == pytest.approx(1-140/190)


def test_opposite_momenta_are_distinct_physical_experiments(evidence):
    data = evidence[0]["measurements"]
    assert HOLDOUTS == {"left": (-.35, -.75), "right": (-.35, .75)}
    for mesh in data["left"]["decisions"]:
        left, right = (data[side]["first_comparison"][mesh] for side in ("left", "right"))
        assert left["gap"] == pytest.approx(right["gap"], abs=1e-12, rel=0)
        assert left["selective_missed"] and not right["selective_missed"]
        assert left["long_overturned"] and not right["long_overturned"]
        effects = data["left"]["relative_reductions"][mesh]
        assert effects[SELECTIVE]["grid_error"] > .005
        assert effects[POLICY]["sine_error"] > .001


def test_observed_agreement_is_separate_from_validation(evidence):
    for case in evidence[0]["measurements"].values():
        for mesh, comparison in case["allocation"].items():
            assert comparison["divergence_tick"] is None and comparison["later_overrides"] == []
            assert comparison["common_prefix"] and comparison["equal_steps"]
            assert comparison["endpoint_gap"] <= 1e-10
            if not comparison["archived_control"]:
                assert comparison["same_endpoint"] and comparison["endpoint_gap"] == 0
            assert case["relative_reductions"][mesh][LONG_FIRST]["same_slots"]


@pytest.mark.parametrize("change", ["missing", "extra", "relabel", "short", "rank", "clock", "winner",
                                     "loser", "mask", "activation", "cutoff"])
def test_first_only_history_rejects_resealed_changes(evidence, change):
    row = _row(evidence)
    assert first_history_v316(row) is not None
    f, = row["forecasts"]
    loser = next(b for b in f["branches"] if b["slot"] != f["selected"])
    if change == "missing":
        row["forecasts"] = []
    elif change == "extra":
        row["forecasts"].append(_row(evidence, LONG_FIRST)["forecasts"][1])
    elif change == "relabel":
        f["tick"] = 1
    elif change == "short":
        loser["defects"].pop()
    elif change == "rank":
        row["attempts"][0]["attempt"]["trials"][0]["rank"] -= 1
    elif change == "clock":
        row["increments"][0] = 0
    elif change == "winner":
        f["selected"] = loser["slot"]
    elif change == "loser":
        loser["action"] *= 1.01
    elif change == "mask":
        row["masks"][-1][1] = True
    elif change == "activation":
        row["activation"]["activated"] = True
    else:
        row["cutoff"] = .00125
    row.pop("fingerprint")
    row["fingerprint"] = stable_hash_v294(row)
    assert first_history_v316(row) is None


def test_common_prefix_checks_even_an_unselected_later_trial(evidence):
    target, long = _row(evidence), _row(evidence, LONG_FIRST)
    decisions = evidence[0]["measurements"]["left"]["decisions"]["fixed-5"]
    assert allocation_v316(target, long, decisions)["common_prefix"]
    long["attempts"][2]["attempt"]["trials"][-1]["condition"] *= 1.001
    assert not allocation_v316(target, long, decisions)["common_prefix"]


def test_bad_archives_stop_before_solving(evidence, tmp_path):
    _, (latest, *others) = evidence
    with pytest.raises(ValueError, match="unordered"):
        run_v316_campaign(latest[:-1], *others, trace_directory=tmp_path/"traces")
    assert not (tmp_path/"traces").exists()
    with pytest.raises(ValueError, match="failed"):
        verify_traces_v316(dict(passed=False), tmp_path)


def test_divergent_selection_is_valid_only_after_a_shared_clock(evidence):
    # Test the comparison itself with a hypothetical later override. The
    # history validator independently binds real selections to branch actions.
    target, long = _row(evidence), _row(evidence, LONG_FIRST)
    paths = deepcopy(evidence[0]["measurements"]["left"]["decisions"]["fixed-5"])
    later = paths[LONG_FIRST]["screens"][1]
    later["selected"] = later["slots"][1]
    long["attempts"][1]["attempt"]["selected"] = later["selected"]
    result = allocation_v316(target, long, paths)
    assert result["common_prefix"] and result["divergence_tick"] == 1
    long["increments"][0] *= 1.000001
    assert not allocation_v316(target, long, paths)["common_prefix"]


def test_missing_initial_forecast_blocks_cost_and_accuracy_claims(evidence):
    stored, prior = evidence
    rows = list(stored["rows"])
    row = _row(evidence)
    row["forecasts"] = []
    row.pop("fingerprint")
    row["fingerprint"] = stable_hash_v294(row)
    rows[JOBS.index(("left", "fixed", FIRST, 5))] = row
    report = report_v316(rows, *prior)
    assert not report["passed"] and not report["gates"]["left/first_only:matched_history"]
    assert report["work"] is None
    assert all(v["relative_reductions"] is None for v in report["measurements"].values())


@pytest.mark.parametrize("change", ["state", "rank", "action", "defect", "slot", "activation", "increment"])
def test_archived_comparison_rejects_physical_or_discrete_changes(evidence, change):
    stored, archives = evidence
    job = ("central", "fixed", FIRST, 5)
    row = deepcopy(stored["rows"][JOBS.index(job)])
    long = next(r for rows in archives for r in rows if r["case"] == "central"
                and r["frame"] == "fixed" and r["timing"] == LONG_FIRST and r["substeps"] == 5)
    paths = stored["measurements"]["central"]["decisions"]["fixed-5"]
    assert allocation_v316(row, long, paths)["common_prefix"]
    if change == "state":
        row["arms"]["parent"]["state"]["q"][0][0] += 1e-5
    elif change == "rank":
        row["attempts"][3]["attempt"]["trials"][-1]["rank"] -= 1
    elif change == "action":
        row["forecasts"][0]["branches"][1]["action"] += 1e-11
    elif change == "defect":
        row["forecasts"][0]["branches"][1]["defects"][0] += 1e-9
    elif change == "slot":
        row["attempts"][3]["attempt"]["trials"][-1]["slot"] = "invalid"
    elif change == "activation":
        row["activation"]["activated"] = True
    else:
        row["increments"][1] += 1e-9
    assert not allocation_v316(row, long, paths)["common_prefix"]
