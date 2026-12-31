"""The admission result must survive the change of coordinates at the fork."""
from copy import deepcopy
import json
from pathlib import Path

import pytest

from gaussian_dynamics import v317_rank as audit
from gaussian_dynamics.molecular_active_v306 import activate_molecular_shapes_v306
from gaussian_dynamics.molecular_midpoint_v302 import _state_from_payload


@pytest.fixture(scope="module")
def forks():
    file = Path(__file__).resolve().parents[1] / "results/v0316_first_evidence.json"
    return {r["frame"]: r for r in json.loads(file.read_text())["rows"]
            if r["case"] == "right" and r["timing"] == "first_only" and r["substeps"] == 20}


def _trial(row, scale):
    # A synthetic fork near the numerical rank boundary. These altered
    # coefficients are never used in the campaign or in a trajectory.
    row = deepcopy(row)
    for field in ("coefficients_real", "coefficients_imag"):
        row["fork"][field][1] = [scale*x for x in row["fork"][field][1]]
    state = _state_from_payload(row["fork"])
    bridge = audit._bridge(row["frame"])
    _, proposal = activate_molecular_shapes_v306(state, bridge, bridge.grid, row["masks"][-1],
                                                 require_full_rank=True)
    row["activation"] = proposal["trials"][0]
    return row


def test_native_rank_can_differ_with_the_same_common_rank_and_rejection(forks):
    fixed, moving = [audit.rank_audit_v317(_trial(forks[frame], 1.19)) for frame in ("fixed", "moving")]
    assert fixed["ok"] and moving["ok"]
    assert fixed["reported_rank"] == fixed["native_rank"] == 60
    assert moving["reported_rank"] == moving["native_rank"] == 61
    assert fixed["common_rank"] == moving["common_rank"] == 60
    assert fixed["native_tail"][0] < fixed["native_cutoff"]
    assert moving["native_tail"][0] > moving["native_cutoff"]
    assert moving["common_tail"][0] < moving["common_cutoff"]


def test_populated_fork_requires_each_measured_rank_and_the_original_veto(forks):
    row = _trial(forks["moving"], 1.19)
    assert audit.rank_audit_v317(row)["ok"]
    spectrum = row["activation"]["projected_shape_metric_spectrum"].copy()
    spectrum[1] = (spectrum[1]+spectrum[2])/2  # Preserve rank and condition.
    for key, value in (("trial_metric_rank", 60), ("trial_metric_rank", 61.),
                       ("trial_metric_rank", 64), ("activated", True),
                       ("projected_shape_metric_spectrum", spectrum),
                       ("projected_shape_rank", 3), ("projected_shape_cutoff", 0.),
                       ("reason", "insufficient_coefficient_population")):
        wrong = dict(row, activation=dict(row["activation"], **{key: value}))
        assert not audit.rank_audit_v317(wrong)["ok"]


def test_population_veto_has_no_trial_solve_or_reported_rank(forks, monkeypatch):
    row = _trial(forks["fixed"], .4)
    monkeypatch.setattr(audit, "_measure", lambda *_: pytest.fail("population gate bypassed"))
    result = audit.rank_audit_v317(row)
    assert result["ok"] and result["population"] < result["threshold"]
    assert result["native_rank"] is result["common_rank"] is result["reported_rank"] is None
    for key, value in (("trial_metric_rank", 60), ("projected_shape_rank", 4),
                       ("coefficient_norm_squared", result["threshold"])):
        wrong = dict(row, activation=dict(row["activation"], **{key: value}))
        assert not audit.rank_audit_v317(wrong)["ok"]
    # A forged low-population receipt cannot suppress an actual activation trial.
    assert not audit.rank_audit_v317(dict(forks["fixed"], activation=row["activation"]))["ok"]
