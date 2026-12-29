"""Native campaign coverage, baseline agreement and adversarial evidence checks."""
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest

from gaussian_dynamics.analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from gaussian_dynamics.molecular_midpoint_v302 import _state_from_payload
from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v308_benchmark import (
    SCHEMA, _differences, _lifecycle, _solver, audit_spatial_v308, run_v308_campaign,
)
from gaussian_dynamics.v308_reference import COMMON, norm
from gaussian_dynamics.v308_spatial import physical_field_v308, spatial_run_v308

RESULTS = Path(__file__).resolve().parents[1] / "results"


@pytest.fixture(scope="module")
def evidence():
    return json.loads((RESULTS / "v0308_soc_spatial_evidence.json").read_text())


def test_committed_spatial_study_recomputes(evidence):
    measurements, gates = audit_spatial_v308(evidence["rows"])
    assert evidence["schema"] == SCHEMA and len(evidence["rows"]) == 32
    assert evidence["passed"] and all(gates.values())
    assert evidence["gates"] == {**gates, "reference": True, "fixed_geometry_budget": True}
    for section in (evidence, evidence["reference"], evidence["basis"]):
        assert not any(section[k] for k in ("continuum_certified", "dataset_certified", "training_eligible"))
        assert section["passed"] and all(section["gates"].values())
    for case, data in measurements.items():
        saved = evidence["measurements"][case]
        np.testing.assert_allclose(data["gauge_differences"], saved["gauge_differences"], atol=1e-11, rtol=0)
        for frame in ("fixed", "moving"):
            values = data[frame]
            for key in ("adjacent_differences", "triplet_populations", "common_errors", "large_box_order"):
                np.testing.assert_allclose(values[key], saved[frame][key], atol=1e-9, rtol=0)
            assert values["comparable_pairs"] == saved[frame]["comparable_pairs"]
            assert 1.99 < values["large_box_order"] < 2.01
            if case == "displaced":
                assert values["small_box_order"] is None
                assert values["comparable_pairs"][1:3] == [False, False]


def test_native_baseline_matches_v307_finest_physical_endpoints(evidence):
    baseline = json.loads((RESULTS / "v0307_adaptive_soc_convergence_evidence.json").read_text())
    gauge = analytic_soc_fixture_v307()[3]
    for row in evidence["rows"]:
        if row["level"] != 0:
            continue
        case = next(c for c in baseline["cases"] if c["name"] == row["case"])
        prior = case["frames"][row["frame"]]["levels"][-1]
        assert row["replayed"] is True and row["substeps"] == prior["substeps"]
        for old, new in zip(prior["checkpoints"], row["checkpoints"], strict=True):
            x, y = [physical_field_v308(_state_from_payload(r["after"]), COMMON.x,
                                        gauge if row["frame"] == "moving" else None) for r in (old, new)]
            assert norm(x-y, COMMON.h) < 1e-9


def test_order_is_suppressed_for_mismatched_histories(evidence):
    rows = deepcopy(evidence["rows"][:8])
    fields = [np.full((4, 4), 2.**(-2*i)) for i in range(8)]
    assert _differences(rows, fields)["large_box_order"] == pytest.approx(2.)
    rows[5]["checkpoints"][0]["mask"] = [True, True]
    assert _differences(rows, fields)["large_box_order"] is None


def test_coverage_and_receipt_identity(evidence):
    rows = deepcopy(evidence["rows"])
    with pytest.raises(ValueError, match="incomplete"):
        audit_spatial_v308(rows[1:])
    rows[0]["admitted"]["p"][1][0] += .1
    with pytest.raises(ValueError, match="integrity"):
        audit_spatial_v308(rows)


def test_resealed_endpoint_and_replay_tampering(evidence):
    rows = deepcopy(evidence["rows"])
    rows[0]["replayed"] = False
    rows[6]["checkpoints"][-1]["after"]["coefficients_real"][0][0] += .01
    for row in (rows[0], rows[6]):
        row.pop("fingerprint")
        row["fingerprint"] = stable_hash_v294(row)
    _, gates = audit_spatial_v308(rows)
    assert not gates["physical_replays"]
    assert not gates["central/fixed:native_reference"]
    assert not gates["central:gauge"]


def test_dormant_and_solver_guards(evidence):
    row = deepcopy(evidence["rows"][0])
    row["checkpoints"][0]["after"]["q"][1][0] += .001
    assert not _lifecycle(row)
    for key in ("scaled_midpoint_residual", "midpoint_svd_residual", "midpoint_null_rhs_relative",
                "midpoint_metric_condition", "energy_hartree_drift", "norm_drift"):
        changed = deepcopy(row)
        changed["diagnostics"]["max_" + key] = 1e11
        assert not _solver(changed)


def test_invalid_job_and_provenance():
    with pytest.raises(ValueError, match="SHA"):
        run_v308_campaign(generation_commit="HEAD")
    with pytest.raises(ValueError, match="workers"):
        run_v308_campaign(generation_commit="a"*40, workers=True)
    with pytest.raises(ValueError, match="invalid spatial"):
        spatial_run_v308("central", "fixed", -1)
