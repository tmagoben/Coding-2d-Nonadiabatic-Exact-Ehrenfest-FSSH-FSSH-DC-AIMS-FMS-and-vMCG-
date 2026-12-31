"""Independent raw comparison of forecast branches and live admissions."""
from copy import deepcopy
import json

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics import v316_traces as traces


def _pair():
    first = dict(forecasts=[dict(tick=0, branches=[1., 2.])],
                 prefix=[dict(birth=dict(selected="a")),
                         dict(propagations=[1.], birth=dict(selected="b"))],
                 tails=dict(parent=[1.]))
    long = deepcopy(first)
    long["forecasts"].append(dict(tick=1, branches=[3., 4.]))
    return first, long


@pytest.mark.parametrize("change", ["branch", "prefix", "tail", "extra"])
def test_identical_decisions_require_exact_forecast_and_path(change):
    first, long = _pair()
    assert traces._same_path(first, long, None)
    if change == "branch":
        long["forecasts"][0]["branches"][1] = 3.
    elif change == "prefix":
        long["prefix"][1]["propagations"][0] = 1
    elif change == "tail":
        long["tails"]["parent"][0] = True
    else:
        first["forecasts"].append(long["forecasts"][1])
    with pytest.raises(ValueError):
        traces._same_path(first, long, None)


def test_later_override_is_valid_only_after_a_common_history():
    first, long = _pair()
    with pytest.raises(ValueError, match="different selections"):
        traces._same_path(first, long, 1)
    long["prefix"][1]["birth"]["selected"] = "c"
    long["tails"]["parent"] = [7.]
    assert not traces._same_path(first, long, 1)
    for tick in (True, 0, 2):
        with pytest.raises(ValueError, match="invalid divergence"):
            traces._same_path(first, long, tick)
    for point in (0, 1):
        changed = deepcopy(long)
        changed["prefix"][point]["propagations"] = [8.]
        with pytest.raises(ValueError, match="before"):
            traces._same_path(first, changed, 1)


def test_pairs_route_and_authenticate_both_sources(tmp_path, monkeypatch):
    monkeypatch.setattr(traces, "CASES", ("central", "left"))
    monkeypatch.setattr(traces, "FRAMES", ("fixed",))
    monkeypatch.setattr(traces, "LEVELS", (5,))
    archive = tmp_path / "archived"
    archive.mkdir()
    report = dict(passed=True, measurements={})
    for case in traces.CASES:
        first, long = _pair()
        if case == "left":
            long["prefix"][1]["birth"]["selected"] = "c"
        cell = dict(divergence_tick=1 if case == "left" else None)
        report["measurements"][case] = dict(allocation={"fixed-5": cell})
        for policy, trace, key in (("first_only", first, "first_trace"), ("long_first", long, "long_trace")):
            trace.update(case=case, frame="fixed", substeps=5, timing=policy)
            cell[key] = trace["fingerprint"] = stable_hash_v294(trace)
            folder = archive if case == "central" and policy == "long_first" else tmp_path
            path = folder / f"{case}-fixed-{policy}-5.json"
            path.write_text(json.dumps(trace))
    assert traces.verify_pairs_v316(report, tmp_path, archive) == dict(
        pairs=2, identical=1, numerical=0, divergent=1, max_live_gap=0., max_preview_gap=0.,
        iteration_differences=0)
    # An altered, divergent tail is scientifically possible, but must still
    # be bound to the recorded control fingerprint.
    long["tails"]["parent"] = [42.]
    for reseal in (False, True):
        if reseal:
            long.pop("fingerprint")
            long["fingerprint"] = stable_hash_v294(long)
        path.write_text(json.dumps(long))
        with pytest.raises(ValueError, match="fingerprint"):
            traces.verify_pairs_v316(report, tmp_path, archive)
    long.pop("fingerprint")
    long["substeps"] = 5.
    cell["long_trace"] = long["fingerprint"] = stable_hash_v294(long)
    path.write_text(json.dumps(long))
    with pytest.raises(ValueError, match="identity"):
        traces.verify_pairs_v316(report, tmp_path, archive)


def _physical_pair():
    state = dict(q=[[0.]], p=[[.3]], width_matrices=[[[1.]]], chirp_matrices=[[[0.]]],
                 coefficients_real=[[1., 0., 0., 0.]], coefficients_imag=[[0.]*4], time_au=.001)
    step = dict(after=state, dt=.001, iterations=2, midpoint_tdse_defect_norm=.01,
                settings=dict(maximum_iterations=24), bridge_fingerprint="b", hamiltonian_fingerprint="h",
                schema="step", scaled_midpoint_residual=.5, midpoint_metric_condition=100.,
                midpoint_svd_residual=1e-14, midpoint_null_rhs_relative=0.,
                active_parameter_indices=list(range(12)), active_shape_mask=[True],
                midpoint_metric_rank=12, require_full_rank=True)
    branches = [dict(slot=s, steps=[deepcopy(step)]) for s in ("a", "b")]
    trace = dict(forecasts=[dict(tick=0, selected="a", branches=branches)],
                 prefix=[dict(metadata={}, after=dict(deepcopy(state), time_au=0.), birth=dict(selected="a")),
                         dict(metadata={}, propagations=[step], birth=dict(selected="b"))],
                 tails=dict(parent=dict(path=[dict(metadata={}, propagations=[deepcopy(step)])])))
    return trace, deepcopy(trace)


@pytest.mark.parametrize("field", ["midpoint_metric_rank", "scaled_midpoint_residual", "dt",
                                   "midpoint_tdse_defect_norm"])
def test_archived_midpoints_match_solver_and_clock(field):
    first, long = _physical_pair()
    long["prefix"][1]["propagations"][0][field] += 1
    with pytest.raises(ValueError, match="midpoint"):
        traces._archived_path(first, long, None, "fixed")


def test_cross_run_iteration_difference_is_counted_and_bounded():
    first, long = _physical_pair()
    step = long["prefix"][1]["propagations"][0]
    step["iterations"] += 1
    assert traces._archived_path(first, long, None, "fixed") == (0., 0., 1)
    with pytest.raises(ValueError, match="different live paths"):
        traces._same_path(first, long, None)
    step["iterations"] += 1
    with pytest.raises(ValueError, match="midpoint"):
        traces._archived_path(first, long, None, "fixed")


def test_archived_spinor_tolerance_covers_live_and_unselected_branch():
    first, long = _physical_pair()
    loser = long["forecasts"][0]["branches"][1]["steps"][0]["after"]
    tail = long["tails"]["parent"]["path"][0]["propagations"][0]["after"]
    loser["q"][0][0] = tail["q"][0][0] = 1e-14
    assert all(0 < v < 1e-10 for v in traces._archived_path(first, long, None, "fixed")[:2])
    with pytest.raises(ValueError, match="initial forecasts"):
        traces._same_path(first, long, None)
    for state in (loser, tail):
        state["q"][0][0] = 1e-5
        with pytest.raises(ValueError, match="physical spinor"):
            traces._archived_path(first, long, None, "fixed")
        state["q"][0][0] = 0.
    long["prefix"][1]["birth"]["selected"] = "c"
    tail["q"][0][0] = .4
    assert traces._archived_path(first, long, 1, "fixed") == (0., 0., 0)
    long["prefix"][1]["propagations"][0]["after"]["q"][0][0] = .4
    with pytest.raises(ValueError, match="physical spinor"):
        traces._archived_path(first, long, 1, "fixed")
