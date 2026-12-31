"""Compare one early forecast with repeated and margin-triggered previews."""
from itertools import product
import json
from pathlib import Path
import platform

import numpy as np
import scipy

from .pre_ml_contract_v294 import stable_hash_v294
from .v308_basis import GRID
from .v308_reference import COMMON, REFERENCE_STEPS
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v310_matched import COUNT
from .v312_clock import FORK, TICKS, TIMES
from .v313_archive import V312_ROWS_HASH
from .v313_candidates import SLOTS
from .v313_joint import EPSILON
from .v314_archive import V313_ROWS_HASH
from .v314_horizon import (ACTION_TIE, HORIZON_TICKS, LONG_FIRST, LONG_TICKS,
                           POLICIES, POLICY, SHORTLIST)
from .v315_analysis import reductions_v315, work_v315
from .v315_archive import V314_ROWS_HASH
from .v315_benchmark import _audit_forecasts
from .v315_margin import CUTOFF, SELECTIVE
from .v316_archive import ARCHIVED, V315_ROWS_HASH, check_archive_v316
from .v316_first import ARMS, BASES, CASES, FIRST, HOLDOUTS, INHERITED, JOBS
from .v316_precision import (CONDITION_RTOL, DEFECT_LIMIT, FIELD_LIMIT, GAIN_LIMIT,
                             compare_first_v316, compare_state_v316, field_gap,
                             initial_forecast_matches, samples_match, trials_match)
from .v316_receipts import (audit_screen_v316, compact_first_v316, first_history_v316,
                            first_rows_v316)

SCHEMA = "gnd-first-birth-v0.30.16-dev"


def _match(group, policy):
    histories = [first_history_v316(row) for row in group]
    return histories[0] is not None and all(h == histories[0] for h in histories)


def _before_choice(attempt):
    return [dict(t, reason="not_selected") if t["reason"] == "admitted" else t
            for t in attempt["trials"]]


def allocation_v316(first, long, decisions):
    """Locate the first causal difference without requiring the policies to agree."""
    archived = first["case"] in INHERITED
    shared = all(first[k] == long[k] for k in ("case", "frame", "initial", "substeps", "operator",
                                               "midpoint_settings", "epsilon"))
    shared &= len(first["forecasts"]) == 1 and bool(long["forecasts"])
    if shared:
        shared &= (initial_forecast_matches(first["forecasts"][0], long["forecasts"][0], first["frame"])
                   if archived else first["forecasts"] == long["forecasts"][:1])
    divergence = None
    for x, y in zip(first["attempts"], long["attempts"]):
        a, b = x["attempt"], y["attempt"]
        u, v = _before_choice(a), _before_choice(b)
        shared &= x["tick"] == y["tick"] and (trials_match(u, v) if archived else u == v)
        if a["selected"] != b["selected"]:
            divergence = x["tick"]
            break
    # The interval ending at the birth still belongs to the common past.
    u, v = (r["increments"][:divergence] for r in (first, long))
    shared &= samples_match(u, v) if archived else u == v
    shared &= first["masks"][:divergence] == long["masks"][:divergence]
    if divergence is None:
        shared &= compare_state_v316(first, long)
        if archived:
            keys = ("activated", "packet_id", "packet_index", "projected_shape_rank",
                    "reason", "trial_metric_rank")
            shared &= all(first["activation"][k] == long["activation"][k] for k in keys)
            shared &= len(first["attempts"]) == len(long["attempts"])
            shared &= first["vetoes"] == long["vetoes"]
        else:
            shared &= all(first[k] == long[k] for k in ("attempts", "births", "activation", "vetoes"))
    gap = field_gap(first["arms"]["parent"]["state"], long["arms"]["parent"]["state"], first["frame"])

    later = [d["tick"] for d in decisions[LONG_FIRST]["screens"][1:] if d["selected"] != d["slots"][0]]
    shared &= divergence == next(iter(later), None)
    target, spread = decisions[FIRST], decisions[POLICY]
    expected = SHORTLIST * LONG_TICKS * (first["substeps"] // TICKS)
    equal = (target["forecast_count"] == 1 and spread["forecast_count"] == COUNT-1
             and target["preview_steps"] == spread["preview_steps"] == expected
             and target["live_steps"] == spread["live_steps"])
    return dict(common_prefix=shared, equal_steps=equal, divergence_tick=divergence,
                later_overrides=later, archived_control=archived, endpoint_gap=gap,
                same_endpoint=first["arms"] == long["arms"],
                first_trace=first["trace_fingerprint"], long_trace=long["trace_fingerprint"])


def _preview_profile(row):
    """Count solved preview steps at each active dimension, including both branches."""
    dimension = {event["tick"]: next(r["rank"] for r in event["attempt"]["trials"]
                                     if r["reason"] == "admitted")
                 for event in row["attempts"] if event["attempt"]["selected"] is not None}
    return [{"tick": f["tick"], "rank": dimension[f["tick"]],
             "steps": sum(len(b["defects"]) for b in f["branches"])}
            for f in row.get("forecasts", [])]


def _compare_allocations(data, gates, lookup):
    for case, result in data.items():
        allocation = result["allocation"] = {}
        if not result["decisions"]:
            continue
        for frame, n in product(FRAMES, LEVELS):
            mesh = f"{frame}-{n}"
            d = result["decisions"][mesh]
            for policy in ARMS:
                d[policy]["preview_profile"] = _preview_profile(lookup[case, frame, policy, n])
            allocation[mesh] = allocation_v316(lookup[case, frame, FIRST, n],
                                               lookup[case, frame, LONG_FIRST, n], d)
            # The margin diagnostics describe the selective control only.
            first = result["first_comparison"][mesh]
            first["selective_forecasted"] = first.pop("forecasted")
            first["selective_missed"] = first.pop("missed")
        gates[f"{case}/shared_prefix"] = all(v["common_prefix"] for v in allocation.values())
        gates[f"{case}/equal_preview_steps"] = all(v["equal_steps"] for v in allocation.values())
        gates[f"{case}/matched_birth_times"] = all(
            d[name]["birth_times"] == d[FIRST]["birth_times"] for d in result["decisions"].values()
            for name in BASES)


def report_v316(rows, rows315, rows314, rows313, rows312):
    """Reconstruct all arms and score physical states against the two independent oracles."""
    controls = check_archive_v316(rows315, rows314, rows313, rows312)
    jobs = JOBS + ARCHIVED
    data, gates = _audit_forecasts(rows, controls, jobs, cases=CASES, arms=ARMS, match=_match,
                                   preview_policies=(*POLICIES, SELECTIVE, FIRST), screen=audit_screen_v316,
                                   compare_first=compare_first_v316, compare_state=compare_state_v316)
    lookup = dict(zip(jobs, rows + controls, strict=True))
    _compare_allocations(data, gates, lookup)
    passed = all(gates.values())
    work = None
    if passed:
        for result in data.values():
            result["relative_reductions"] = reductions_v315(result, primary=FIRST, bases=BASES)
        work = work_v315(data, inherited=INHERITED, held_out=HOLDOUTS, cases=CASES, arms=ARMS)
    return dict(schema=SCHEMA, rows=rows, measurements=data, gates=gates, passed=passed, work=work,
                runtime=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                v312_rows_hash=V312_ROWS_HASH, v313_rows_hash=V313_ROWS_HASH,
                v314_rows_hash=V314_ROWS_HASH, v315_rows_hash=V315_ROWS_HASH,
                controls=list(BASES), archived_paths=len(controls), primary=FIRST, equal_step_control=POLICY,
                packet_cap=COUNT, moving_shapes=1, fork_time=TIMES[FORK], threshold=EPSILON,
                initial={k: list(v) for k, v in CASES.items()}, holdouts=list(HOLDOUTS),
                times=list(TIMES), substeps=list(LEVELS), dictionary=list(SLOTS), shortlist=SHORTLIST,
                selective_cutoff=CUTOFF, initial_forecast_ticks=LONG_TICKS, later_forecast_ticks=0,
                action_tie=ACTION_TIE, action_tie_ticks=HORIZON_TICKS,
                grid=dict(half_domain=GRID.L, spacing=GRID.h),
                sine=dict(half_domain=COMMON.L, spacing=COMMON.h, steps=REFERENCE_STEPS),
                archive_limits=dict(field=FIELD_LIMIT, defects=DEFECT_LIMIT, gain=GAIN_LIMIT,
                                    condition_rtol=CONDITION_RTOL),
                continuum_certified=False, training_eligible=False)


def run_v316_campaign(rows315, rows314, rows313, rows312, *, workers=2, trace_directory=None):
    check_archive_v316(rows315, rows314, rows313, rows312)
    rows = first_rows_v316(workers=workers, trace_directory=trace_directory)
    return report_v316(rows, rows315, rows314, rows313, rows312)


def verify_traces_v316(report, directory):
    """Rebuild all fresh compact rows from the sealed raw receipts without propagation."""
    if report.get("schema") != SCHEMA or report.get("passed") is not True:
        raise ValueError("failed first-birth campaign")
    for row, job in zip(report["rows"], JOBS, strict=True):
        path = Path(directory) / ("-".join(map(str, job)) + ".json")
        compact = dict(compact_first_v316(json.loads(path.read_text())), replayed=True)
        compact["fingerprint"] = stable_hash_v294(compact)
        if compact != row:
            raise ValueError("trace differs from stored first-birth row")
    return len(JOBS)
