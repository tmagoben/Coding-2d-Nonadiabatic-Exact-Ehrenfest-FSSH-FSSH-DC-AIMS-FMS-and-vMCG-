"""Raw provenance and physical comparison of initial policy interventions."""
from copy import deepcopy
import json

import pytest

from gaussian_dynamics import v317_traces as traces
from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v313_candidates import SLOTS
from gaussian_dynamics.v317_seed import FIRST, LOCK, SEED


def _trace(case, timing, selected=LOCK):
    trials = [dict(slot=s, reason="admitted" if s == selected else "not_selected",
                   dimension=20, rank=20, block_rank=8, condition=430., basis_condition=2.,
                   predicted_gain=.0004, measured_gain=.0004, state_loss=0., energy_jump_hartree=0.)
              for s in SLOTS]
    state = dict(q=[[0.], [0.]], p=[[.3], [1.3 if selected == LOCK else -.7]], time_au=0.,
                 width_matrices=[[[1.]], [[1.]]], chirp_matrices=[[[0.]], [[0.]]],
                 coefficients_real=[[1., 0., 0., 0.], [0.]*4], coefficients_imag=[[0.]*4, [0.]*4])
    step = dict(after=dict(deepcopy(state), time_au=.001), dt=.001, iterations=3,
                midpoint_tdse_defect_norm=.01, settings=dict(maximum_iterations=24),
                bridge_fingerprint="b", hamiltonian_fingerprint="h", schema="step",
                scaled_midpoint_residual=.1, midpoint_metric_condition=100.,
                midpoint_svd_residual=1e-14, midpoint_null_rhs_relative=0.,
                active_parameter_indices=list(range(20)), active_shape_mask=[True, False],
                midpoint_metric_rank=20, require_full_rank=True)
    born = dict(after=state, metadata={}, birth=dict(selected=selected, trials=trials))
    tail = dict(initial_mask=[True, False], path=[dict(metadata={}, propagations=[step])])
    return dict(case=case, frame="fixed", timing=timing, substeps=5, initial=[0., .3],
                operator="h", epsilon=5e-6, shape=[1., 0.], schema=traces.TRACE_SCHEMA,
                prefix=[born], tails=dict(parent=tail),
                forecasts=[] if timing == SEED else [dict(tick=0, selected=selected)])


def _write(folder, trace):
    trace.pop("fingerprint", None)
    trace["fingerprint"] = stable_hash_v294(trace)
    (folder / f"{trace['case']}-fixed-{trace['timing']}-5.json").write_text(json.dumps(trace))
    return trace["fingerprint"]


def _verify(tmp_path, monkeypatch, seed, first, same):
    case = seed["case"]
    monkeypatch.setattr(traces, "CASES", [case])
    monkeypatch.setattr(traces, "FRAMES", ["fixed"])
    monkeypatch.setattr(traces, "LEVELS", [5])
    archive = tmp_path / "archive"
    archive.mkdir(exist_ok=True)
    cell = dict(seed_trace=_write(tmp_path, seed), same_first=same,
                first_trace=_write(archive if case in traces.INHERITED else tmp_path, first))
    report = dict(passed=True, measurements={case: dict(comparison={"fixed-5": cell})})
    return traces.verify_pairs_v317(report, tmp_path, archive)


def test_different_first_choice_allows_new_future_but_requires_common_search(tmp_path, monkeypatch):
    a, b = _trace("chirp_left", SEED), _trace("chirp_left", FIRST, "momentum:-1")
    b["tails"]["parent"]["path"][0]["propagations"][0]["after"]["q"][0][0] = .2
    result = _verify(tmp_path, monkeypatch, a, b, False)
    assert result["pairs"] == result["divergent"] == 1 and result["identical"] == 0
    with pytest.raises(ValueError, match="agreement"):
        _verify(tmp_path, monkeypatch, a, b, True)
    b["prefix"][0]["birth"]["trials"][-1]["condition"] += 1e-9
    with pytest.raises(ValueError, match="searches"):
        _verify(tmp_path, monkeypatch, a, b, False)


@pytest.mark.parametrize("change", ["seed_preview", "extra_preview", "parent", "omitted", "tail"])
def test_resealed_changes_remain_detectable_on_new_launch(tmp_path, monkeypatch, change):
    a, b = _trace("speed_left", SEED), _trace("speed_left", FIRST)
    assert _verify(tmp_path, monkeypatch, a, b, True)["identical"] == 1
    if change == "seed_preview":
        a["forecasts"] = b["forecasts"]
    elif change == "extra_preview":
        b["forecasts"] *= 2
    elif change == "parent":
        a["prefix"][0]["after"]["chirp_matrices"][0][0][0] = .01
    elif change == "omitted":
        for trace in (a, b):
            trace["prefix"][0]["birth"]["trials"].pop()
    else:
        b["tails"]["parent"]["path"][0]["propagations"][0]["iterations"] += 1
    with pytest.raises(ValueError):
        _verify(tmp_path, monkeypatch, a, b, True)


def test_earlier_trace_requires_bounded_midpoints_and_common_parent(tmp_path, monkeypatch):
    a, b = _trace("central", SEED), _trace("central", FIRST)
    b["prefix"][0]["birth"]["trials"][-1]["condition"] += 1e-9
    step = b["tails"]["parent"]["path"][0]["propagations"][0]
    step["iterations"] += 1
    step["after"]["q"][0][0] = 1e-14
    result = _verify(tmp_path, monkeypatch, a, b, True)
    assert result["iteration_differences"] == result["numerical"] == 1
    assert 0 < result["max_live_gap"] < 1e-10
    step["after"]["q"][0][0] = 1e-5
    with pytest.raises(ValueError, match="spinor"):
        _verify(tmp_path, monkeypatch, a, b, True)
    step["iterations"] += 1
    with pytest.raises(ValueError, match="midpoint"):
        _verify(tmp_path, monkeypatch, a, b, True)
    b["prefix"][0]["after"]["q"][0][0] = 1e-14
    with pytest.raises(ValueError, match="parent"):
        _verify(tmp_path, monkeypatch, a, b, True)


def test_rebuild_rows_and_authenticate_raw_identity(tmp_path, monkeypatch):
    raw = _trace("central", SEED)
    fingerprint = _write(tmp_path, raw)
    monkeypatch.setattr(traces, "JOBS", [("central", "fixed", SEED, 5)])
    monkeypatch.setattr(traces, "compact_seed_v317", lambda t: dict(trace_fingerprint=t["fingerprint"]))
    row = dict(trace_fingerprint=fingerprint, replayed=True)
    row["fingerprint"] = stable_hash_v294(row)
    report = dict(passed=True, rows=[row])
    assert traces.verify_traces_v317(report, tmp_path) == 1
    with pytest.raises(ValueError, match="failed"):
        traces.verify_traces_v317(dict(report, passed=False), tmp_path)
    with pytest.raises(ValueError, match="compact"):
        traces.verify_traces_v317(dict(report, rows=[dict(row, replayed=1)]), tmp_path)
    raw["shape"][0] = .9
    _write(tmp_path, raw)
    with pytest.raises(ValueError, match="fingerprint"):
        traces.verify_traces_v317(report, tmp_path)
