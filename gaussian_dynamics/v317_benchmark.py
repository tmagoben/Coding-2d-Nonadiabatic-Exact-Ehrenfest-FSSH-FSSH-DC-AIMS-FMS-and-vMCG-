"""Seven-packet SOC audit with independent initial shapes and a timing control."""
from itertools import product
import platform

import numpy as np
import scipy

from .v308_basis import GRID
from .v308_reference import COMMON, REFERENCE_STEPS
from .v310_benchmark import _audit_pairs
from .v310_matched import COUNT
from .v311_benchmark import _component_checks
from .v311_projection import projection_errors_v311
from .v312_clock import FORK, TIMES
from .v313_benchmark import _candidate_gauge_gap, _decision_summary
from .v313_candidates import SLOTS
from .v313_joint import EPSILON
from .v314_benchmark import _refined_sine
from .v314_horizon import ACTION_TIE, HORIZON_TICKS, LONG_TICKS
from .v315_analysis import _first_trials, reductions_v315, work_v315
from .v315_benchmark import _audit_forecasts
from .v316_precision import CONDITION_RTOL, DEFECT_LIMIT, FIELD_LIMIT, GAIN_LIMIT
from .v317_analysis import common_state_v317, compare_v317, first_search_v317
from .v317_archive import ARCHIVED, V316_ROWS_HASH, check_archive_v317
from .v317_cross import (CASE, CELLS, CROSS_JOBS, INTERVENTIONS, MINUS_EARLY, PLUS_LATE,
                         cross_history_v317)
from .v317_rank import rank_audit_v317
from .v317_receipts import audit_screen_v317, seed_history_v317
from .v317_reference import reference_contrast_v317, refinement_v317
from .v317_seed import ARMS, BASES, CASES, FIRST, FRAMES, HOLDOUTS, INHERITED, JOBS, LEVELS, LOCK, SEED, SHAPES

SCHEMA = "gnd-seed-v0.30.17-dev"


def _matched(group, policy):
    if policy in INTERVENTIONS:
        events = [cross_history_v317(row) for row in group]
    else:
        events = [seed_history_v317(row) for row in group]
    if any(event is None for event in events):
        return False
    if group[0]["case"] in INHERITED or policy in INTERVENTIONS:
        return all(item == events[0] for item in events)
    # The proposed extra shape is never used. Require identical admissions,
    # veto reasons and projected ranks. Rebuild the full rejected metric in
    # each native parameterization and in common coordinates below.
    signatures = [(h[0][0], h[1], r["activation"]["reason"], r["activation"]["projected_shape_rank"])
                  for h, r in zip(events, group, strict=True)]
    return all(sig == signatures[0] for sig in signatures)


def _ranks(case, result, lookup, gates, names, prefix):
    ranks = result["proposal_ranks"] = {}
    for name in names:
        group = ranks[name] = {}
        for frame, n in product(FRAMES, LEVELS):
            group[f"{frame}-{n}"] = rank_audit_v317(lookup[case, frame, name, n])
        same_frame = all(len({group[f"{f}-{n}"]["native_rank"] for n in LEVELS}) == 1 for f in FRAMES)
        common = len({r["common_rank"] for r in group.values()}) == 1
        gates[f"{prefix}/{name}:rank_reconstruction"] = (all(r["ok"] for r in group.values())
                                                         and same_frame and common)
    result["native_rank_agreement"] = all(len({r["native_rank"] for r in group.values()}) == 1
                                          for group in ranks.values())


def _effects(cells):
    """Signed physical error differences, positive if the positive kick is worse."""
    effects = {}
    for metric in ("grid_error", "sine_error", "triplet_error"):
        a, b, c, d = (cells[k]["parent"][metric] for k in (SEED, PLUS_LATE, MINUS_EARLY, FIRST))
        effects[metric] = dict(plus_minus_early=a-c, plus_minus_late=b-d, delay_plus=b-a,
                               delay_minus=d-c, interaction=(b-a)-(d-c), observed=a-d)
    return effects


def _cross_audit(rows, data, gates, lookup):
    """Hold the clock fixed to separate the first sign from the final admission time."""
    cases = {CASE: CASES[CASE]}
    plans = {key: key for key in INTERVENTIONS}
    results, checks = _audit_pairs(rows, CROSS_JOBS, plans, projection=projection_errors_v311,
                                  history_check=_matched, arms=("parent",), cases=cases, shapes=SHAPES)
    gates.update({f"cross/{k}": ok for k, ok in checks.items()})
    result = results[CASE]
    _ranks(CASE, result, lookup, gates, plans, "cross")
    result.update(decisions={}, effects=None, candidate_gauge_gaps={})
    if not all(checks.values()) or not data[CASE]["decisions"]:
        return result
    consistent = True
    for frame, n in product(FRAMES, LEVELS):
        key = f"{frame}-{n}"
        arms = {name: lookup[CASE, frame, name, n] for name in CELLS}
        cell = result["decisions"][key] = {name: _decision_summary(row) for name, row in arms.items()}
        for name, (slot, ticks) in CELLS.items():
            consistent &= (cell[name]["birth_times"] == [0., *(TIMES[i] for i in ticks)]
                           and cell[name]["slots"][0] == slot
                           and arms[name]["operator"] == arms[SEED]["operator"]
                           and _first_trials(arms[name]) == _first_trials(arms[SEED]))
        # At either sign only the final time should change on the observed histories.
        for x, y in ((SEED, PLUS_LATE), (MINUS_EARLY, FIRST)):
            consistent &= (cell[x]["slots"] == cell[y]["slots"]
                           and arms[x]["attempts"][:-1] == arms[y]["attempts"][:-1]
                           and arms[x]["increments"][:34] == arms[y]["increments"][:34])
    gates["cross/isolated_schedule"] = consistent
    result["refined_sine"] = _refined_sine(CASE, lookup, result, cases=cases, plans=plans, shapes=SHAPES)
    gates["cross/refined_sine"] = all(e < 5e-4 for test in result["refined_sine"]
                                      for e in test["errors"].values())
    for name in plans:
        gaps = [_candidate_gauge_gap(lookup[CASE, "fixed", name, n], lookup[CASE, "moving", name, n])
                for n in LEVELS]
        result["candidate_gauge_gaps"][name] = gaps
        gates[f"cross/{name}:candidate_gauge"] = all(v is not None and v <= GAIN_LIMIT for v in gaps)
        gates[f"cross/{name}:projection"] = _component_checks(result["endpoints"], name, "parent")
    return result


def report_v317(rows, rows316, rows315, rows314, rows313, rows312, *, cross_rows):
    controls = check_archive_v317(rows316, rows315, rows314, rows313, rows312)
    jobs = JOBS + ARCHIVED
    data, gates = _audit_forecasts(
        rows, controls, jobs, cases=CASES, arms=ARMS, match=_matched, preview_policies=(FIRST,),
        screen=audit_screen_v317, compare_first=first_search_v317, compare_state=common_state_v317,
        shapes=SHAPES, require_equal_exposure=False)
    lookup = dict(zip(jobs+CROSS_JOBS, rows+controls+cross_rows, strict=True))
    for case, result in data.items():
        compare_v317(case, result, lookup, gates)
        _ranks(case, result, lookup, gates, ARMS, case)
        if case in HOLDOUTS:
            refined = result["refined_fd"] = refinement_v317(case, lookup, max(LEVELS))
            gates[f"{case}/refined_fd"] = all(e < 5e-4 for test in refined for e in test["errors"].values())
        contrast = reference_contrast_v317(case, lookup, result["endpoints"], max(LEVELS))
        result["reference_contrast"] = contrast
        gates[f"{case}/contrast_closure"] = contrast["closure"] < 1e-18
    cross = _cross_audit(cross_rows, data, gates, lookup)
    passed = all(gates.values())
    work = None
    if passed:
        for result in data.values():
            result["relative_reductions"] = reductions_v315(result, primary=SEED, bases=BASES)
        work = work_v315(data, inherited=INHERITED, held_out=HOLDOUTS, cases=CASES, arms=ARMS)
        cross["effects"] = {key: _effects({**data[CASE]["endpoints"][key], **off_diagonal})
                            for key, off_diagonal in cross["endpoints"].items()}
    return dict(schema=SCHEMA, rows=rows, cross_rows=cross_rows, measurements=data, cross=cross,
                gates=gates, passed=passed, work=work, primary=SEED, controls=list(BASES), lock=LOCK,
                runtime=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                v316_rows_hash=V316_ROWS_HASH, archived_paths=len(controls), holdouts=list(HOLDOUTS),
                initial={c: [*qp, *SHAPES[c]] for c, qp in CASES.items()},
                initial_columns=["q", "p", "width", "chirp"], cross_case=CASE,
                packet_cap=COUNT, moving_shapes=1, fork_time=TIMES[FORK], threshold=EPSILON,
                times=list(TIMES), substeps=list(LEVELS), dictionary=list(SLOTS),
                forecast_ticks=LONG_TICKS, action_tie=ACTION_TIE, action_tie_ticks=HORIZON_TICKS,
                grid=dict(half_domain=GRID.L, spacing=GRID.h),
                sine=dict(half_domain=COMMON.L, spacing=COMMON.h, steps=REFERENCE_STEPS),
                archive_limits=dict(field=FIELD_LIMIT, defects=DEFECT_LIMIT, gain=GAIN_LIMIT,
                                    condition_rtol=CONDITION_RTOL),
                continuum_certified=False, training_eligible=False)
