"""Recompute all reported physical comparisons and challenge the crossed schedules."""
from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v317_archive import ARCHIVED
from gaussian_dynamics.v317_benchmark import report_v317
from gaussian_dynamics.v317_cross import (CASE, CROSS_JOBS, MINUS_EARLY, PLUS_LATE,
                                          cross_history_v317)
from gaussian_dynamics.v317_reference import squared_contrast_v317
from gaussian_dynamics.v317_seed import (ARMS, CASES, FIRST, FRAMES, HOLDOUTS, INHERITED, JOBS,
                                         LEVELS, LOCK, SEED)


@pytest.fixture(scope="module")
def evidence():
    root = Path(__file__).resolve().parents[1] / "results"
    stored, *prior = [json.loads((root / f"{stem}_evidence.json").read_text()) for stem in (
        "v0317_seed", "v0316_first", "v0315_margin", "v0314_horizon", "v0313_joint",
        "v0312_residual_clock")]
    return stored, [p["rows"] for p in prior]


def test_seed_campaign_rescores_independently(evidence):
    original, prior = evidence
    report = report_v317(original["rows"], *prior, cross_rows=original["cross_rows"])
    assert report["passed"] and all(report["gates"].values())
    assert report["gates"] == original["gates"] and report["work"] == original["work"]
    assert set(JOBS+ARCHIVED) == set(product(CASES, FRAMES, ARMS, LEVELS))
    assert len(JOBS) == 192 and len(ARCHIVED) == 144 and len(CROSS_JOBS) == 12
    assert report["packet_cap"] == 7 and report["moving_shapes"] == 1
    assert not report["training_eligible"] and not report["continuum_certified"]
    for group, cases in (("inherited", INHERITED), ("new", HOLDOUTS), ("all", CASES)):
        for k, t in report["work"][group].items():
            assert t["paths"] == 6*len(cases) and t["births"] == 6*t["paths"]
            assert t["total_steps"] == (140 if k == FIRST else 80)*14*len(cases)
    for case, result in report["measurements"].items():
        saved = original["measurements"][case]
        assert result["decisions"] == saved["decisions"]
        assert [a["nodes"] for a in result["refined_sine"]] == [575, 1151]
        for mesh, cells in result["endpoints"].items():
            decisions = result["decisions"][mesh]
            assert decisions[SEED]["slots"][0] == LOCK
            assert decisions[SEED]["forecast_count"] == 0
            assert decisions[FIRST]["forecast_count"] == 1
            for policy in ARMS:
                values = cells[policy]["parent"]
                for metric in ("grid_error", "sine_error", "triplet_error", "norm_squared"):
                    assert values[metric] == pytest.approx(
                        saved["endpoints"][mesh][policy]["parent"][metric], abs=1e-11, rel=0)
                assert all(v["rank"] == 7 for v in values["components"].values())
            contrast = result["relative_reductions"][mesh][FIRST]
            assert contrast["total_step_reduction"] == pytest.approx(3/7)
            assert contrast["same_slots"] == (decisions[FIRST]["slots"] == decisions[SEED]["slots"])
        assert result["reference_contrast"]["closure"] < 1e-18
    for key, effects in report["cross"]["effects"].items():
        for metric in ("grid_error", "sine_error"):
            for name, v in effects[metric].items():
                assert v == pytest.approx(original["cross"]["effects"][key][metric][name], abs=1e-11)


def test_observed_counterexamples_do_not_define_acceptance(evidence):
    results = evidence[0]["measurements"]
    for case, result in results.items():
        for mesh, pair in result["comparison"].items():
            assert pair["same_first"] == (case not in ("width_right", CASE))
            if pair["same_first"]:
                assert pair["same_times"] and pair["same_slots"] and pair["endpoint_gap"] < 1e-10
                if case in HOLDOUTS:
                    assert pair["same_endpoint"] and pair["endpoint_gap"] == 0.
            else:
                assert not pair["same_slots"] and pair["endpoint_gap"] > 1e-10
                assert pair["same_times"] == (case == "width_right")
    width, chirp = (results[c] for c in ("width_right", CASE))
    assert width["reference_contrast"]["sine"] > 0 and chirp["reference_contrast"]["sine"] < 0
    assert all(t["difference"] > 0 for t in width["refined_fd"])
    assert [t["nodes"] for t in chirp["refined_fd"]] == [111, 223, 447, 895]
    assert [t["difference"] > 0 for t in chirp["refined_fd"]] == [True, False, False, False]
    assert chirp["reference_contrast"]["sampled_sine"] < 0
    assert not width["native_rank_agreement"]
    for frame, native in (("fixed", 60), ("moving", 61)):
        for name in (SEED, FIRST):
            rank = width["proposal_ranks"][name][f"{frame}-20"]
            assert rank["ok"] and rank["native_rank"] == native and rank["common_rank"] == 60


def test_counterfactual_effects_compare_like_times(evidence):
    result = evidence[0]["cross"]
    for k, d in result["decisions"].items():
        assert d[SEED]["birth_times"] == d[MINUS_EARLY]["birth_times"]
        assert d[FIRST]["birth_times"] == d[PLUS_LATE]["birth_times"]
        assert d[SEED]["slots"] == d[PLUS_LATE]["slots"]
        assert d[FIRST]["slots"] == d[MINUS_EARLY]["slots"]
        for metric, sign in (("grid_error", 1), ("sine_error", -1)):
            e = result["effects"][k][metric]
            assert sign*e["plus_minus_early"] > 0 and sign*e["plus_minus_late"] > 0
            assert e["observed"] == pytest.approx(e["plus_minus_early"]-e["delay_minus"])
            assert e["interaction"] == pytest.approx(e["plus_minus_late"]-e["plus_minus_early"])


@pytest.mark.parametrize("change", ["sign", "clock", "policy", "shape", "rank", "preview"])
def test_crossed_receipt_rejects_resealed_changes(evidence, change):
    row = deepcopy(evidence[0]["cross_rows"][0])
    assert cross_history_v317(row) is not None
    if change == "sign":
        row["attempts"][0]["attempt"]["selected"] = "momentum:-1"
    elif change == "clock":
        row["attempts"][-1]["tick"] -= 1
    elif change == "policy":
        row["timing"] = MINUS_EARLY
    elif change == "shape":
        row["shape"][1] = .08
    elif change == "rank":
        row["activation"]["trial_metric_rank"] = 60
    else:
        row["forecasts"].append({})
    row.pop("fingerprint")
    row["fingerprint"] = stable_hash_v294(row)
    assert cross_history_v317(row) is None


def test_reference_shift_sign_for_complex_spinors():
    rng = np.random.default_rng(317)
    u, v, r, s = rng.normal(size=(4, 7, 4)) + 1j*rng.normal(size=(4, 7, 4))
    h = .125
    x, y = (squared_contrast_v317(u, v, ref, h) for ref in (r, s))
    assert x == pytest.approx(h*(np.linalg.norm(u-r)**2 - np.linalg.norm(v-r)**2))
    assert y-x == pytest.approx(2*h*np.vdot(r-s, u-v).real)
