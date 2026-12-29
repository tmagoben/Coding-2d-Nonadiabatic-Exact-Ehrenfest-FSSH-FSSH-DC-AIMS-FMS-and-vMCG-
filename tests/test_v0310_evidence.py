"""Reconstruct the matched SOC measurements and challenge the pairing rules."""
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v310_benchmark import (
    JOBS, PAIRS, SCHEMA, _validate_row, audit_controls_v310, run_v310_campaign,
)


@pytest.fixture(scope="module")
def evidence():
    path = Path(__file__).resolve().parents[1] / "results/v0310_matched_soc_evidence.json"
    return json.loads(path.read_text())


@pytest.fixture(scope="module")
def reconstructed(evidence):
    data, gates = audit_controls_v310(evidence["rows"])
    assert all(gates.values()) and gates == evidence["gates"] and evidence["passed"]
    return data


def _reseal(row):
    row.pop("fingerprint")
    row["fingerprint"] = stable_hash_v294(row)


def test_control_grid_and_endpoint_reconstruction(evidence, reconstructed):
    assert evidence["schema"] == SCHEMA
    assert len(evidence["rows"]) == len(JOBS) == 96
    assert (evidence["completed"], evidence["blocked"]) == (84, 12)
    assert len({r["trace_fingerprint"] for r in evidence["rows"]}) == 96
    assert sum(r["diagnostics"]["microsteps"] for r in evidence["rows"]) == 16800
    assert not any(evidence[k] for k in ("continuum_certified", "dataset_certified", "training_eligible"))
    for label, group in reconstructed.items():
        for arm, m in group["arms"].items():
            stored = evidence["measurements"][label]["arms"][arm]
            if label.endswith("/A") and arm == "delayed_7_active":
                assert m["endpoints"] is stored["endpoints"] is None
                assert len(m["blocked_metric"]) == 6
                for key, s in m["blocked_metric"].items():
                    assert s["rank"] == stored["blocked_metric"][key]["rank"] < s["dimension"] == 32
                    assert s["null_rhs_relative"] > 2e-8
                continue
            assert len(m["endpoints"]) == 6
            for mesh, scores in m["endpoints"].items():
                assert scores == pytest.approx(stored["endpoints"][mesh], rel=0, abs=1e-11)
            np.testing.assert_allclose(m["gauge_errors"], stored["gauge_errors"], rtol=0, atol=1e-11)
            for frame, values in m["refinement"].items():
                assert 1.98 < values["order"] < 2.02
                assert values["order"] == pytest.approx(stored["refinement"][frame]["order"], abs=1e-4)


def test_signs_and_size_of_observed_contrasts_on_both_frames_and_all_meshes(evidence, reconstructed):
    # These directions are empirical results. They never enter candidate selection.
    comparisons = 0
    for label, group in reconstructed.items():
        recorded = evidence["measurements"][label]["fine_fixed_contrasts"]
        for kind, (left, right) in PAIRS.items():
            a, b = (group["arms"][name]["endpoints"] for name in (left, right))
            contrast = group["fine_fixed_contrasts"][kind]
            if kind == "activation" and label.endswith("/A"):
                assert b is contrast is recorded[kind] is None
                continue
            for metric in ("grid_error", "sine_error"):
                for mesh in a:
                    assert b[mesh][metric] < a[mesh][metric]
                    comparisons += 1
                x, y = a["fixed-20"][metric], b["fixed-20"][metric]
                expected = dict(difference=y-x, reduction_percent=100*(x-y)/x)
                assert contrast[metric] == pytest.approx(expected, abs=1e-10)
                assert recorded[kind][metric] == pytest.approx(expected, abs=1e-7)
        for metric in ("grid_error", "sine_error"):
            assert recorded["earlier_births"][metric]["reduction_percent"] > 58
            assert recorded["eighth_packet"][metric]["reduction_percent"] < 21
    assert comparisons == 120


def test_incomplete_reordered_or_corrupt_grid(evidence):
    rows = deepcopy(evidence["rows"])
    with pytest.raises(ValueError, match="incomplete"):
        audit_controls_v310(rows[:-1])
    with pytest.raises(ValueError, match="unordered"):
        audit_controls_v310(rows[::-1])
    rows[0]["replayed"] = False
    with pytest.raises(ValueError, match="integrity"):
        audit_controls_v310(rows)
    _reseal(rows[0])
    assert not _validate_row(rows[0])


def test_resealed_prefix_mismatch_is_rejected(evidence):
    rows = deepcopy(evidence["rows"])
    early = next(r for r in rows if r["arm"] == "early_7")
    early["prefixes"]["earlier_births"] = "0"*64
    _reseal(early)
    with pytest.raises(ValueError, match="paired paths"):
        audit_controls_v310(rows)


@pytest.mark.parametrize("key,match", [("trace_fingerprint", "duplicate"), ("operator", "operator")])
def test_receipts_must_be_distinct_and_use_the_same_grid_within_each_frame(evidence, key, match):
    rows = deepcopy(evidence["rows"])
    rows[0][key] = rows[1][key] if key == "trace_fingerprint" else "0"*64
    _reseal(rows[0])
    with pytest.raises(ValueError, match=match):
        audit_controls_v310(rows)


def test_invalid_schedule_geometry_activation_and_solver(evidence):
    base = next(r for r in evidence["rows"] if r["arm"] == "delayed_7")
    for field, value in (("index", 5), ("geometry", [0.]*4), ("rank", 19),
                         ("condition", 6e9), ("measured_gain", 0.)):
        row = deepcopy(base)
        row["births"][1][field] = value
        with pytest.raises(ValueError):
            _validate_row(row)
    for field in ("applied", "proposed"):
        row = deepcopy(base)
        row[field] = [[7, [True, True]]]
        with pytest.raises(ValueError, match="activation"):
            _validate_row(row)
    for key in base["diagnostics"]:
        row = deepcopy(base)
        row["diagnostics"][key] = 1e12
        assert not _validate_row(row)
    blocked = next(r for r in evidence["rows"] if r["status"] == "blocked")
    with pytest.raises(ValueError, match="schedule"):
        _validate_row(dict(blocked, status="complete"))


def test_resealed_endpoint_cannot_reuse_stored_accuracy(evidence):
    rows = deepcopy(evidence["rows"])
    row = next(r for r in rows if r["case"] == "central" and r["sequence"] == "A"
               and r["arm"] == "early_8" and r["substeps"] == 5)
    row["last_state"]["coefficients_real"][0][0] += .01
    _reseal(row)
    _, gates = audit_controls_v310(rows)
    assert not gates["central/A/early_8/reference"]
    assert not gates["central/A/early_8/gauge"]


def test_workers_and_trace_directory_are_checked_before_generation(tmp_path):
    for workers in (True, 0, -1, 1.5):
        with pytest.raises(ValueError, match="workers"):
            run_v310_campaign(workers=workers)
    (tmp_path/"keep").touch()
    with pytest.raises(ValueError, match="empty"):
        run_v310_campaign(trace_directory=tmp_path)
