"""Reconstruct the selective forecast comparison against four seven-packet controls."""
from itertools import product
import json
from pathlib import Path
import platform

import numpy as np
import scipy

from .analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from .pre_ml_contract_v294 import stable_hash_v294
from .v308_basis import GRID
from .v308_reference import COMMON, REFERENCE_STEPS
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v310_benchmark import _audit_pairs
from .v310_matched import COUNT
from .v311_benchmark import _component_checks
from .v311_projection import projection_errors_v311
from .v312_clock import FORK, TIMES
from .v313_archive import V312_ROWS_HASH
from .v313_benchmark import _candidate_gauge_gap
from .v313_candidates import SLOTS
from .v313_joint import EPSILON, INITIAL
from .v314_archive import V313_ROWS_HASH
from .v314_benchmark import _paired_previews, _refined_sine
from .v314_horizon import (ACTION_TIE, HORIZON_TICKS, JOBS as FORECAST_JOBS, LONG_TICKS,
                           POLICIES, SHORTLIST)
from .v315_analysis import decision_summary_v315, first_comparison_v315, reductions_v315, work_v315
from .v315_archive import V314_ROWS_HASH, check_archive_v315
from .v315_calibration import calibration_v315
from .v315_margin import ARMS, BASES, CASES, CUTOFF, GAIN_FLOOR, HOLDOUTS, JOBS, SELECTIVE, screen_v315
from .v315_receipts import compact_margin_v315, decisions_v315, margin_history_v315, margin_rows_v315

SCHEMA = "gnd-margin-v0.30.15-dev"
ARCHIVED = tuple(product(INITIAL, FRAMES, ("original_residual", "joint"), LEVELS)) + FORECAST_JOBS


def _match(group, policy):
    histories = [margin_history_v315(r) for r in group]
    return histories[0] is not None and all(h == histories[0] for h in histories)


def _preview_pair(left, right, gauge, screen):
    # A skipped forecast still adds a packet. Count *all* births for endpoint checks.
    schedule = {d["tick"]: (count, d["ticks"]) for count, d in enumerate(decisions_v315(left, screen=screen), 2)
                if d["ticks"]}
    return dict(_paired_previews(left, right, gauge, schedule=schedule), forecasts=len(schedule))


def _exact_state(a, b):
    return all(a[k] == b[k] for k in ("fork", "arms", "diagnostics", "increments", "masks"))


def _compare_paths(case, lookup, result, gates, arms, screen, compare_first, compare_state,
                   require_equal_exposure):
    consistent = matched = True
    first = {}
    for frame, n in product(FRAMES, LEVELS):
        key = f"{frame}-{n}"
        rows = {name: lookup[case, frame, name, n] for name in arms}
        first[key] = compare_first(rows)
        decisions, states = {}, {}
        for name, row in rows.items():
            d = decisions[name] = decision_summary_v315(row, screen=screen)
            actions = tuple(d["birth_times"]), tuple(d["slots"])
            consistent &= compare_state(states.setdefault(actions, row), row)
        result["decisions"][key] = decisions
        matched &= all(abs(d["packet_time"] - decisions["joint"]["packet_time"]) < 1e-14
                       for d in decisions.values())
    result["first_comparison"] = first
    gates[f"{case}/identical_actions"] = consistent
    if require_equal_exposure:
        gates[f"{case}/matched_packet_time"] = matched
    else:
        result["matched_packet_time"] = matched
    gates[f"{case}/common_first_search"] = all(t["consistent"] for t in first.values())
    gates[f"{case}/first_crossover"] = len({tuple(t["switches"]) for t in first.values()}) == 1


def _audit_forecasts(rows, controls, jobs, *, cases, arms, match, preview_policies, screen,
                     compare_first=first_comparison_v315, compare_state=_exact_state,
                     shapes=None, require_equal_exposure=True):
    """Use the same reference solvers and numerical limits for every allocation policy."""
    combined = rows + controls
    data, gates = _audit_pairs(combined, jobs, {k: k for k in arms}, projection=projection_errors_v311,
                               history_check=match, arms=("parent",), cases=cases, shapes=shapes)
    lookup = dict(zip(jobs, combined, strict=True))
    operators = {r["frame"]: r["operator"] for r in controls}
    gates["same_operators"] = all(r["operator"] == operators[r["frame"]] for r in combined)
    gauge = analytic_soc_fixture_v307()[3]
    for case, result in data.items():
        result.update(candidate_gauge_gaps={}, preview_gauge={}, decisions={}, relative_reductions=None)
        for name in arms:
            gaps = [_candidate_gauge_gap(lookup[case, "fixed", name, n], lookup[case, "moving", name, n])
                    for n in LEVELS]
            result["candidate_gauge_gaps"][name] = gaps
            gates[f"{case}/{name}:candidate_gauge"] = all(v is not None and v <= 1e-14 for v in gaps)
            gates[f"{case}/{name}/parent:projection"] = _component_checks(result["endpoints"], name, "parent")
        if not all(gates[f"{case}/{name}:matched_history"] for name in arms):
            continue
        result["refined_sine"] = _refined_sine(case, lookup, result, cases=cases, plans=arms, shapes=shapes)
        gates[f"{case}/refined_sine"] = all(e < 5e-4 for test in result["refined_sine"]
                                           for e in test["errors"].values())
        for name in preview_policies:
            pairs = [_preview_pair(lookup[case, "fixed", name, n], lookup[case, "moving", name, n], gauge, screen)
                     for n in LEVELS]
            result["preview_gauge"][name] = pairs
            gates[f"{case}/{name}:preview_gauge"] = all(
                p["per_five_ticks"] <= 1e-14 and p["physical_gap"] < 1e-6 for p in pairs)
        _compare_paths(case, lookup, result, gates, arms, screen, compare_first, compare_state,
                       require_equal_exposure)
    return data, gates


def report_v315(rows, rows314, rows313, rows312):
    """Recompute both physical references without relying on archived scores."""
    controls = check_archive_v315(rows314, rows313, rows312)
    jobs = JOBS + ARCHIVED
    data, gates = _audit_forecasts(rows, controls, jobs, cases=CASES, arms=ARMS, match=_match,
                                   preview_policies=(*POLICIES, SELECTIVE), screen=screen_v315)
    passed = all(gates.values())
    if passed:
        for result in data.values():
            result["relative_reductions"] = reductions_v315(result)
    return dict(schema=SCHEMA, rows=rows, measurements=data, gates=gates, passed=passed,
                calibration=calibration_v315(rows314), work=work_v315(data) if passed else None,
                runtime=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                v312_rows_hash=V312_ROWS_HASH, v313_rows_hash=V313_ROWS_HASH, v314_rows_hash=V314_ROWS_HASH,
                controls=list(BASES), archived_paths=len(controls), primary=SELECTIVE,
                packet_cap=COUNT, moving_shapes=1, fork_time=TIMES[FORK], threshold=EPSILON,
                initial={k: list(v) for k, v in CASES.items()}, holdouts=list(HOLDOUTS),
                times=list(TIMES), substeps=list(LEVELS), dictionary=list(SLOTS), shortlist=SHORTLIST,
                cutoff=CUTOFF, gain_floor=GAIN_FLOOR, forecast_ticks=LONG_TICKS,
                action_tie=ACTION_TIE, action_tie_ticks=HORIZON_TICKS,
                grid=dict(half_domain=GRID.L, spacing=GRID.h),
                sine=dict(half_domain=COMMON.L, spacing=COMMON.h, steps=REFERENCE_STEPS),
                continuum_certified=False, training_eligible=False)


def run_v315_campaign(rows314, rows313, rows312, *, workers=2, trace_directory=None):
    check_archive_v315(rows314, rows313, rows312)
    rows = margin_rows_v315(workers=workers, trace_directory=trace_directory)
    return report_v315(rows, rows314, rows313, rows312)


def verify_traces_v315(report, directory):
    """Offline raw-trace check. Full numerical replay is part of a fresh run."""
    if report.get("schema") != SCHEMA or report.get("passed") is not True:
        raise ValueError("failed margin campaign")
    for row, job in zip(report["rows"], JOBS, strict=True):
        path = Path(directory) / ("-".join(map(str, job)) + ".json")
        compact = dict(compact_margin_v315(json.loads(path.read_text())), replayed=True)
        compact["fingerprint"] = stable_hash_v294(compact)
        if compact != row:
            raise ValueError("trace differs from stored margin row")
    return len(JOBS)
