"""Verify the forecast allocation independently of the live first-birth selector."""
from .v306_benchmark import _sealed
from .v310_benchmark import _record_pair, _run_pairs
from .v314_horizon import LONG_TICKS, SHORTLIST
from .v315_margin import screen_v315
from .v315_receipts import _compact_forecasts, margin_history_v315
from .v316_first import (CASES, FIRST, JOBS, SETTINGS, TRACE_SCHEMA,
                         first_run_v316, replay_first_v316)


def audit_screen_v316(policy, tick, trials):
    if policy != FIRST:
        return screen_v315(policy, tick, trials)
    # The long-first control at zero has exactly the required two finalists
    # and horizon. Later the unconstrained instantaneous winner must win.
    return screen_v315("long_first" if tick == 0 else "joint", tick, trials)


def first_history_v316(row):
    history = margin_history_v315(row, screen=audit_screen_v316, cases=CASES, solvers=SETTINGS)
    if history is None or row["timing"] != FIRST:
        return history
    events = history[1]
    if (not events or events[0][0] != 0 or len(events[0][1]) != SHORTLIST
            or events[0][2] != LONG_TICKS or any(ticks or slots[0] != winner
                                                 for _, slots, ticks, winner in events[1:])):
        return None
    return history


def compact_first_v316(trace):
    job = tuple(trace[k] for k in ("case", "frame", "timing", "substeps"))
    if (trace.get("schema") != TRACE_SCHEMA or type(job[-1]) is not int
            or job not in JOBS or not _sealed(trace)):
        raise ValueError("invalid first-birth experiment trace")
    return _compact_forecasts(trace, audit_screen_v316, SETTINGS, first_history_v316)


def _job(job, directory):
    return _record_pair(job, directory, first_run_v316, replay_first_v316, compact=compact_first_v316)


def first_rows_v316(*, workers=2, trace_directory=None):
    jobs = sorted(JOBS, key=lambda j: -j[-1])
    rows = _run_pairs(_job, jobs, workers, trace_directory)
    lookup = dict(zip(jobs, rows, strict=True))
    return [lookup[j] for j in JOBS]
