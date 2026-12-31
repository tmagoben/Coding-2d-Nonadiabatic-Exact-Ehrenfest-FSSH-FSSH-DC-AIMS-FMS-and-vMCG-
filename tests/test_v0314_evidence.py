"""Validate physical comparisons and independent reconstruction of rejected alternatives."""
from copy import deepcopy
import json
from pathlib import Path

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v314_benchmark import (BASES, SCHEMA, report_v314, run_v314_campaign,
                                               verify_traces_v314)
from gaussian_dynamics.v314_horizon import JOBS, LONG_FIRST, POLICY
from gaussian_dynamics.v314_receipts import horizon_history_v314
from gaussian_dynamics.v314_sensitivity import sensitivity_v314, sweep_summary_v314


@pytest.fixture(scope="module")
def evidence():
    root = Path(__file__).resolve().parents[1] / "results"
    report, a, b = (json.loads((root / name).read_text()) for name in
                    ("v0314_horizon_evidence.json", "v0313_joint_evidence.json",
                     "v0312_residual_clock_evidence.json"))
    return report, a["rows"], b["rows"]


def test_fresh_physical_scores_and_controlled_comparisons(evidence):
    stored, a, b = evidence
    rows, sweep = stored["rows"], stored["sensitivity"]["rows"]
    actual = report_v314(rows, a, b, sweep)
    assert actual["passed"] and actual["gates"] == stored["gates"] and all(actual["gates"].values())
    assert stored["schema"] == SCHEMA and len(rows) == len(JOBS) == 48
    assert stored["packet_cap"] == 7 and stored["moving_shapes"] == 1
    assert not stored["training_eligible"] and not stored["continuum_certified"]
    assert sum(r["diagnostics"]["microsteps"] for r in rows) == 8960
    assert sum(len(b["defects"]) for r in rows for f in r["forecasts"] for b in f["branches"]) == 9520
    assert len(sweep) == 6 and all(v == [26] for v in actual["sensitivity"]["switches"].values())
    for case, result in actual["measurements"].items():
        old = stored["measurements"][case]
        assert result["decisions"] == old["decisions"]
        assert [d["nodes"] for d in result["refined_sine"]] == [575, 1151]
        for mesh, cells in result["endpoints"].items():
            for name in (*BASES, POLICY, LONG_FIRST):
                v = cells[name]["parent"]
                for key in ("grid_error", "sine_error", "norm_squared", "triplet_error"):
                    assert v[key] == pytest.approx(old["endpoints"][mesh][name]["parent"][key], abs=1e-11, rel=0)
                assert all(c["rank"] == 7 and c["closure"] < 1e-17 for c in v["components"].values())
                d = result["decisions"][mesh][name]
                assert d["packet_time"] == pytest.approx(.498)
                assert d["birth_times"] == [0., .001, .003, .007, .017, .034]
            for name in (POLICY, LONG_FIRST):
                d = result["decisions"][mesh][name]
                changed = name == LONG_FIRST and case == "reverse"
                assert d["changed"] == int(changed)
                assert d["preview_steps"] == (12 if name == POLICY else 22)*int(mesh.split("-")[1])
                effects = result["relative_reductions"][name][mesh]
                for base, v in effects.items():
                    assert v["same_times"] and v["packet_time_change"] == 0
                    for k in ("grid_error", "sine_error"):
                        assert v[k] == pytest.approx(1-cells[name]["parent"][k]/cells[base]["parent"][k])
                if changed:
                    assert .003 < effects["joint"]["grid_error"] < .005
                    assert 0 < effects["original_residual"]["grid_error"] < .001
                else:
                    assert effects["joint"]["same_slots"] and effects["joint"]["grid_error"] == 0


def test_bad_controls_stop_before_propagation(evidence, tmp_path):
    _, a, b = evidence
    traces = tmp_path / "traces"
    with pytest.raises(ValueError, match="unordered"):
        run_v314_campaign(a[:-1], b, trace_directory=traces)
    assert not traces.exists()
    with pytest.raises(ValueError, match="failed"):
        verify_traces_v314(dict(passed=False), tmp_path)


@pytest.mark.parametrize("bad", ["tick", "missing", "swapped", "negative", "short", "drift", "winner", "action"])
def test_compact_reconstruction_rejects_bad_forecasts(evidence, bad):
    stored, _, _ = evidence
    row = deepcopy(stored["rows"][JOBS.index(("reverse", "fixed", LONG_FIRST, 10))])
    assert horizon_history_v314(row) is not None
    f = row["forecasts"][0]
    loser = f["branches"][0]
    if bad == "tick":
        f["tick"] = 1
    elif bad == "missing":
        f["branches"].pop(0)
    elif bad == "swapped":
        f["branches"].reverse()
    elif bad == "negative":
        loser["defects"][0] *= -1
    elif bad == "short":
        loser["defects"].pop()
    elif bad == "drift":
        loser["diagnostics"]["norm_drift"] = 1.
    elif bad == "winner":
        f["selected"] = loser["slot"]
    else:
        loser["action"] *= 1.01
    assert horizon_history_v314(row) is None


def test_sweep_requires_real_coverage_and_matching_first_forecast(evidence):
    stored, _, _ = evidence
    rows = stored["rows"]
    sweeps = deepcopy(stored["sensitivity"]["rows"])
    with pytest.raises(ValueError, match="unordered"):
        sensitivity_v314(sweeps[::-1], rows)
    sweeps[0]["curves"]["momentum:+1"][29] *= 1.0001
    with pytest.raises(ValueError, match="invalid"):
        sensitivity_v314(sweeps, rows)
    sweeps[0].pop("fingerprint")
    sweeps[0]["fingerprint"] = stable_hash_v294(sweeps[0])
    with pytest.raises(ValueError, match="disagrees"):
        sensitivity_v314(sweeps, rows)
    invalid = dict(case="reverse", frame="fixed", substeps=5, branches=[dict(slot="momentum:-1")]*2)
    with pytest.raises(ValueError, match="sweep"):
        sweep_summary_v314(dict(invalid, fingerprint=stable_hash_v294(invalid)))
