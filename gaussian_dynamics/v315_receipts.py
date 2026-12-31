"""Audit all birth decisions, including the absence of work on skipped branches."""
from .v306_benchmark import _sealed
from .v310_benchmark import _record_pair, _run_pairs
from .v312_clock import ORIGINAL
from .v313_benchmark import _history, _incomplete_metric
from .v313_candidates import validate_trials_v313
from .v313_joint import EPSILON, INITIAL, _compact_joint
from .v314_receipts import _compact_previews, _preview_winner
from .v315_margin import (CASES, CUTOFF, JOBS, SELECTIVE, SETTINGS, TRACE_SCHEMA,
                          margin_run_v315, replay_margin_v315, screen_v315)


def decisions_v315(row, *, screen=screen_v315):
    """Reconstruct the shortlist and duration using only local candidate records."""
    return [dict(screen(row["timing"], e["tick"], e["attempt"]["trials"]),
                 selected=e["attempt"]["selected"])
            for e in row["attempts"] if e["attempt"]["selected"] is not None]


def _audit_history(row, screen, cases, solvers, activation_check):
    policy = row["timing"]
    old_control = row["case"] in INITIAL and policy in ("joint", "original_residual")
    if not old_control and not isinstance(row.get("forecasts"), list):
        return None
    if row.get("cutoff") != (CUTOFF if policy == SELECTIVE else None):
        return None
    # First check clock, vetoes, admissibility, masks and inclusions. The
    # prescribed arm can veto even if alternatives survive. The other arms
    # must explain their accepted sequence by local scores or preview actions.
    sequence = ORIGINAL if policy == "original_residual" else [b["winner"]["slot"] for b in row["births"]]
    history = _history(row, (EPSILON, sequence), cases=cases, solvers=solvers, activation_check=activation_check)
    if history is None:
        return None
    if policy != "original_residual" and row["vetoes"]:
        used = set()
        for event in row["attempts"]:
            search = event["attempt"]
            if search["selected"] is None:
                if not validate_trials_v313(search, used):
                    return None
            else:
                used.add(search["selected"])
    forecasts = iter(row.get("forecasts", []))
    signatures = []
    for d in decisions_v315(row, screen=screen):
        tick, slots, ticks = d["tick"], d["slots"], d["ticks"]
        if ticks:
            winner = _preview_winner(next(forecasts, None), tick, row["substeps"], slots, ticks)
        elif policy == "original_residual":
            winner = ORIGINAL[len(signatures)]
        else:
            winner = slots[0]
        if winner != d["selected"]:
            return None
        signatures.append((tick, tuple(slots), ticks, winner))
    if list(forecasts):
        return None
    return history, signatures


def margin_history_v315(row, *, screen=screen_v315, cases=CASES, solvers=SETTINGS,
                        activation_check=_incomplete_metric):
    try:
        return _audit_history(row, screen, cases, solvers, activation_check)
    except (KeyError, TypeError, AttributeError, IndexError, ValueError, OverflowError):
        return None


def compact_margin_v315(trace):
    job = tuple(trace[k] for k in ("case", "frame", "timing", "substeps"))
    if (trace.get("schema") != TRACE_SCHEMA or type(job[-1]) is not int
            or job not in JOBS or not _sealed(trace)):
        raise ValueError("invalid selective experiment trace")
    return _compact_forecasts(trace, screen_v315, SETTINGS, margin_history_v315)


def _compact_forecasts(trace, screen, solvers, history):
    row = dict(_compact_joint(trace, solvers=solvers), cutoff=trace["cutoff"])
    schedule = [(d["tick"], d["ticks"]) for d in decisions_v315(row, screen=screen) if d["ticks"]]
    row["forecasts"] = _compact_previews(trace, schedule, solvers[row["case"]])
    if history(row) is None:
        raise ValueError("invalid selective experiment history")
    return row


def _job(job, directory):
    return _record_pair(job, directory, margin_run_v315, replay_margin_v315, compact=compact_margin_v315)


def margin_rows_v315(*, workers=2, trace_directory=None):
    jobs = sorted(JOBS, key=lambda j: -j[-1])
    rows = _run_pairs(_job, jobs, workers, trace_directory)
    lookup = dict(zip(jobs, rows, strict=True))
    return [lookup[j] for j in JOBS]
