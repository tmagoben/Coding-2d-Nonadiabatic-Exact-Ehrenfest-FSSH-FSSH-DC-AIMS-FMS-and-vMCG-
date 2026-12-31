"""Reconstruct the causal searches and score the 2 x 2 SOC experiment."""
from dataclasses import asdict
from itertools import product
import math
import platform

import numpy as np
import scipy

from .v308_basis import GRID
from .v308_reference import COMMON, REFERENCE_STEPS
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v310_benchmark import _audit_pairs, _lifecycle
from .v310_matched import COUNT
from .v311_benchmark import _component_checks
from .v311_projection import projection_errors_v311
from .v312_clock import FORK, TIMES
from .v312_benchmark import _summary
from .v313_archive import V312_ROWS_HASH, check_archive_v313, controls_match_v313
from .v313_candidates import SLOTS, validate_trials_v313
from .v313_joint import EPSILON, FIXED, HOLDOUTS, INITIAL, JOBS, PLANS, SOLVERS, joint_rows_v313

SCHEMA = "gnd-joint-spawn-v0.30.13-dev"
CONTRASTS = {
    "selection_residual": ("original_residual", "joint"),
    "selection_fixed": ("original_uniform", "ranked"),
    "timing_prescribed": ("original_uniform", "original_residual"),
    "timing_ranked": ("ranked", "joint"),
    "both": ("original_uniform", "joint"),
}


def _incomplete_metric(row):
    trial = row["activation"]
    return (trial["activated"] is False and trial["reason"] == "incomplete_active_metric"
            and 0 < trial["trial_metric_rank"] < 8*COUNT+8)


def _history(row, plan, *, cases=INITIAL, solvers=SOLVERS, fixed_ticks=FIXED,
             activation_check=_incomplete_metric):
    """Recompute trigger ticks, eligible argmax, vetoes and accepted identities."""
    eps, sequence = plan
    increments = row["increments"]
    if (row["initial"] != list(cases[row["case"]]) or row["epsilon"] != eps
            or row.get("midpoint_settings") != asdict(solvers[row["case"]])
            or len(increments) != FORK or len(row["births"]) != COUNT-1
            or any(type(x) not in (int, float) or not math.isfinite(x) or x < 0 for x in increments)):
        return None
    entries = iter(row["attempts"])
    events, admitted, slots, blocked = [], [], [], []
    eta = 0.
    for tick, delta in enumerate([0., *increments]):
        if tick >= FORK or len(slots) == COUNT-1:
            break
        eta += delta
        if tick and not (tick in fixed_ticks if eps is None else eta > eps):
            continue
        item = next(entries, None)
        if item is None or type(item["tick"]) is not int or item["tick"] != tick:
            return None
        search = item["attempt"]
        required = sequence[len(slots)] if sequence is not None else None
        if not validate_trials_v313(search, set(slots), required):
            return None
        selected = search["selected"]
        events.append((tick, selected, tuple(r["reason"] for r in search["trials"])))
        if selected is None:
            if tick == 0:
                return None
            blocked.append(tick)
            continue
        winner = next(r for r in search["trials"] if r["slot"] == selected)
        if winner != row["births"][len(slots)]["winner"]:
            return None
        admitted.append(tick)
        slots.append(selected)
        eta = 0.
    if (len(slots) != COUNT-1 or next(entries, None) is not None or blocked != row["vetoes"]
            or not _lifecycle(row, plan=(admitted, slots), times=TIMES, fork_index=FORK, arms=("parent",))):
        return None
    # Activation was audited but never applied. Verify this fixture's rejected trial.
    if not activation_check(row):
        return None
    return events, row["activation"]["trial_metric_rank"]


def _matched(group, plan):
    histories = [_history(row, plan) for row in group]
    return bool(histories) and histories[0] is not None and all(h == histories[0] for h in histories)


def _candidate_gauge_gap(left, right):
    """Compare the complete search, including nonwinning gains in each frame."""
    def scores(row):
        return {(event["tick"], trial["slot"], metric): trial[metric]
                for event in row["attempts"] for trial in event["attempt"]["trials"]
                for metric in ("predicted_gain", "measured_gain") if metric in trial}

    a, b = scores(left), scores(right)
    if not a or a.keys() != b.keys():
        return None
    return max(abs(a[k]-b[k]) for k in a)


def _decision_summary(row):
    slots = [b["winner"]["slot"] for b in row["births"]]
    trials = [s["attempt"]["trials"] for s in row["attempts"]]
    return dict(_summary(row), slots=slots, candidates=sum(map(len, trials)),
                eligible=sum(t["reason"] in ("admitted", "not_selected") for search in trials for t in search))


def _contrasts(cells, decisions):
    result = {}
    for name, (base, target) in CONTRASTS.items():
        before, after = cells[base]["parent"], cells[target]["parent"]
        a, b = decisions[base], decisions[target]
        effect = dict(same_times=a["birth_times"] == b["birth_times"], same_slots=a["slots"] == b["slots"],
                      packet_time_change=b["packet_time"]-a["packet_time"])
        for metric in ("grid_error", "sine_error"):
            effect[metric] = 1.-after[metric]/before[metric] if before[metric] else None
        result[name] = effect
    return result


def audit_joint_v313(rows, archived_rows):
    matched = controls_match_v313(rows, archived_rows)
    data, gates = _audit_pairs(rows, JOBS, PLANS, projection=projection_errors_v311,
                               history_check=_matched, arms=("parent",), cases=INITIAL)
    gates["v312_controls"] = matched
    operators = {r["frame"]: r["operator"] for r in archived_rows}
    gates["same_operators"] = all(r["operator"] == operators[r["frame"]] for r in rows)
    by_job = dict(zip(JOBS, rows, strict=True))
    for case, result in data.items():
        result["candidate_gauge_gaps"] = {}
        for name in PLANS:
            gaps = [_candidate_gauge_gap(by_job[case, "fixed", name, n], by_job[case, "moving", name, n])
                    for n in LEVELS]
            result["candidate_gauge_gaps"][name] = gaps
            gates[f"{case}/{name}:candidate_gauge"] = all(v is not None and v <= 1e-14 for v in gaps)
            gates[f"{case}/{name}/parent:projection"] = _component_checks(result["endpoints"], name, "parent")
        # Identical actions must reproduce both stored states, coefficients,
        # clock increments and solver diagnostics, even across policies.
        result["decisions"] = {}
        consistent = True
        for frame, n in product(FRAMES, LEVELS):
            group = {name: by_job[case, frame, name, n] for name in PLANS}
            records = {}
            for name, row in group.items():
                key = tuple((b["time"], b["winner"]["slot"]) for b in row["births"])
                state = tuple(row[k] for k in ("fork", "arms", "diagnostics", "increments", "masks"))
                if records.setdefault(key, state) != state:
                    consistent = False
            result["decisions"][f"{frame}-{n}"] = {k: _decision_summary(r) for k, r in group.items()}
        gates[f"{case}/identical_actions"] = consistent
        # Equal exposure is an observed match, never an input to the clock.
        gates[f"{case}/matched_packet_time"] = all(
            abs(cell["packet_time"] - decisions["original_uniform"]["packet_time"]) < 1e-14
            for decisions in result["decisions"].values() for cell in decisions.values())
        valid = all(ok for k, ok in gates.items() if not k.endswith(":references")
                    and ("/" not in k or k.startswith(case+"/")))
        result["relative_reductions"] = None
        if valid:
            result["relative_reductions"] = {
                mesh: _contrasts(cells, result["decisions"][mesh]) for mesh, cells in result["endpoints"].items()}
    return data, gates


def report_v313(rows, archived_rows):
    measurements, gates = audit_joint_v313(rows, archived_rows)
    return dict(schema=SCHEMA, rows=rows, measurements=measurements, gates=gates, passed=all(gates.values()),
                runtime=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                v312_rows_hash=V312_ROWS_HASH, packet_cap=COUNT, moving_shapes=1, fork_time=TIMES[FORK],
                initial={k: list(qp) for k, qp in INITIAL.items()}, holdouts=list(HOLDOUTS),
                threshold=EPSILON, fixed_ticks=list(FIXED), dictionary=list(SLOTS), tie_tolerance=1e-14,
                times=list(TIMES), substeps=list(LEVELS), contrasts={k: list(v) for k, v in CONTRASTS.items()},
                grid=dict(half_domain=GRID.L, spacing=GRID.h),
                sine=dict(half_domain=COMMON.L, spacing=COMMON.h, steps=REFERENCE_STEPS),
                continuum_certified=False, dataset_certified=False, training_eligible=False)


def run_v313_campaign(archived_rows, *, workers=2, trace_directory=None):
    check_archive_v313(archived_rows)
    rows = joint_rows_v313(workers=workers, trace_directory=trace_directory)
    return report_v313(rows, archived_rows)
