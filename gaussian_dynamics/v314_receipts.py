"""Bind preview actions to the physical clock, the parent and both newborn branches."""
from itertools import pairwise
import math

from .v306_benchmark import _sealed
from .v310_benchmark import _record_pair, _run_pairs
from .v312_clock import TIMES
from .v313_benchmark import _history
from .v313_candidates import _finite, validate_trials_v313
from .v313_joint import EPSILON, SOLVERS, _compact_joint
from .v314_horizon import (ACTION_TIE, HORIZON_TICKS, JOBS, SHORTLIST, TRACE_SCHEMA, horizon_run_v314,
                           duration_ticks_v314, replay_horizon_v314, shortlist_v314, targets_v314)
from .v314_steps import compact_steps_v314, valid_diagnostics_v314


def _embedding(actual, slot):
    """Reconstruct a sibling from the unpropagated accepted inclusion in 1D."""
    kind, sign = slot.split(":")
    step = int(sign)
    root = math.sqrt(actual["width_matrices"][0][0][0])
    dq = step / root if kind == "position" else 0.
    dp = step * root if kind == "momentum" else 0.
    return dict(actual, q=actual["q"][:-1] + [[actual["q"][0][0]+dq]],
                p=actual["p"][:-1] + [[actual["p"][0][0]+dp]])


def action_v314(tick, substeps, defects, ticks=HORIZON_TICKS):
    """Integrate retained midpoint samples independently of the stored score."""
    times = [TIMES[tick], *targets_v314(tick, substeps, ticks)]
    if (not isinstance(defects, list) or len(defects) != len(times)-1
            or any(not _finite(v) or v < 0 for v in defects)):
        raise ValueError("invalid preview defect samples")
    return math.fsum((b-a)*r**2 for (a, b), r in zip(pairwise(times), defects, strict=True))


def _preview_winner(item, tick, substeps, slots, ticks):
    if (not item or type(item["tick"]) is not int or item["tick"] != tick
            or [b["slot"] for b in item["branches"]] != slots):
        return None
    actions = []
    for branch in item["branches"]:
        score = action_v314(tick, substeps, branch["defects"], ticks)
        if (not _finite(branch["action"]) or score != branch["action"]
                or not valid_diagnostics_v314(branch["diagnostics"], len(branch["defects"]))):
            return None
        actions.append(score)
    winner = next(s for s, a in zip(slots, actions) if a <= min(actions) + ACTION_TIE * (ticks / HORIZON_TICKS))
    return winner if item["selected"] == winner else None


def _audit_history(row):
    """Rebuild the shortlist, integration and choice before checking the birth clock."""
    forecasts = iter(row["forecasts"])
    signatures, selected, used = [], [], set()
    for event in row["attempts"]:
        tick, search = event["tick"], event["attempt"]
        ticks = duration_ticks_v314(row["timing"], tick)
        if type(tick) is not int or not 0 <= tick < len(TIMES)-ticks:
            return None
        # A prescribed-slot check verifies the entire local search without
        # requiring the instantaneous leader to win. A veto needs zero survivors.
        if not validate_trials_v313(search, used, search["selected"]):
            return None
        slots = shortlist_v314(search["trials"])
        if not slots:
            continue
        if len(slots) != SHORTLIST:
            return None
        item = next(forecasts, None)
        winner = _preview_winner(item, tick, row["substeps"], slots, ticks)
        if winner is None or winner != search["selected"]:
            return None
        selected.append(winner)
        used.add(winner)
        signatures.append((tick, tuple(slots), winner))
    if len(selected) != len(row["births"]) or next(forecasts, None) is not None:
        return None
    history = _history(row, (EPSILON, selected))
    return None if history is None else (history, signatures)


def horizon_history_v314(row):
    try:
        return _audit_history(row)
    except (KeyError, TypeError, AttributeError, IndexError, ValueError, OverflowError):
        return None


def _compact_previews(trace, schedule, settings):
    path = trace["prefix"] + trace["tails"]["parent"]["path"]
    summaries = []
    for (tick, ticks), search in zip(schedule, trace["forecasts"], strict=True):
        cp = path[tick]
        if search["tick"] != tick:
            raise ValueError("preview recorded at wrong birth")
        targets = targets_v314(tick, trace["substeps"], ticks)
        live = []
        for point in path[tick+1:tick+1+ticks]:
            live.extend(point["propagations"])
            if "birth" in point:
                break
        branches = []
        for trial in search["branches"]:
            slot, steps = trial["slot"], trial["steps"]
            start = _embedding(cp["after"], slot)
            audit = compact_steps_v314(steps, start, cp["metadata"]["active_shape_mask"],
                                       targets, settings, trace["operator"])
            if steps[0]["bridge_fingerprint"] != live[0]["bridge_fingerprint"]:
                raise ValueError("incorrect preview bridge")
            if slot == cp["birth"]["selected"] and steps[:len(live)] != live:
                raise ValueError("chosen preview differs from live propagation before next birth")
            branches.append(dict(audit, slot=slot, action=trial["action"], endpoint=steps[-1]["after"]))
        summaries.append(dict(tick=search["tick"], selected=search["selected"], branches=branches))
    return summaries


def compact_horizon_v314(trace):
    """Check both branches, including overlapping live steps before any later insertion."""
    if trace.get("schema") != TRACE_SCHEMA or not _sealed(trace):
        raise ValueError("invalid horizon trace")
    row = _compact_joint(trace)
    schedule = [(k, duration_ticks_v314(trace["timing"], k))
                for k, cp in enumerate(trace["prefix"]) if "birth" in cp]
    row["forecasts"] = _compact_previews(trace, schedule, SOLVERS[trace["case"]])
    if horizon_history_v314(row) is None:
        raise ValueError("invalid finite-horizon decision history")
    return row


def _job(job, directory):
    return _record_pair(job, directory, horizon_run_v314, replay_horizon_v314, compact=compact_horizon_v314)


def horizon_rows_v314(*, workers=2, trace_directory=None):
    jobs = sorted(JOBS, key=lambda j: -j[-1])
    rows = _run_pairs(_job, jobs, workers, trace_directory)
    lookup = dict(zip(jobs, rows, strict=True))
    return [lookup[j] for j in JOBS]
