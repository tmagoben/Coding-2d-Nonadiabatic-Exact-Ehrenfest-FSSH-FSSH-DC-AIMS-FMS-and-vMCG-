"""Controlled birth-order, displacement and single-birth clock interventions."""
from itertools import product

from .v306_benchmark import _sealed
from .v308_reference import CASES
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v310_benchmark import _compact, _record_pair, _run_pairs
from .v310_matched import SCHEDULES, SLOTS, _run_pair

# Move the higher-gain negative momentum displacement to the first
# post-initial birth. All other relative directions retain their places.
SWAP = (SLOTS[0], SLOTS[-1], *SLOTS[2:-1], SLOTS[1])
CLOSER = (*SWAP[:2], "position:-2", *SWAP[3:])
PLANS = {
    "swap_early": (SCHEDULES["early"], SWAP),
    "swap_delayed": (SCHEDULES["delayed"], SWAP),
    "closer_early": (SCHEDULES["early"], CLOSER),
    "closer_delayed": (SCHEDULES["delayed"], CLOSER),
    "advance_one": ((0, 1, *SCHEDULES["delayed"][2:]), CLOSER),
}
JOBS = tuple(product(CASES, FRAMES, PLANS, LEVELS))
TRACE_SCHEMA = "gnd-birth-order-trace-v0.30.11-dev"


def birth_run_v311(case, frame, timing, substeps):
    """Simulate the designated pair with no reference fields or fitted coefficients."""
    if case not in CASES or frame not in FRAMES or timing not in PLANS:
        raise ValueError("invalid birth experiment identity")
    if type(substeps) is not int or substeps < 1:
        raise ValueError("substeps must be a positive integer")
    indices, slots = PLANS[timing]
    return _run_pair(case, frame, timing, substeps, indices, slots, TRACE_SCHEMA)


def replay_births_v311(trace):
    if trace.get("schema") != TRACE_SCHEMA or not _sealed(trace):
        raise ValueError("birth trace schema or fingerprint mismatch")
    rebuilt = birth_run_v311(*(trace[k] for k in ("case", "frame", "timing", "substeps")))
    if rebuilt != trace:
        raise ValueError("birth replay mismatch")
    return rebuilt


def _compact_births(trace):
    # Preserve the first post-initial embedding for an offline nested-space test.
    index = PLANS[trace["timing"]][0][1]
    cp = trace["prefix"][index]
    return dict(_compact(trace), arrival=dict(before=cp["propagations"][-1]["after"], after=cp["after"]))


def _job(job, directory):
    return _record_pair(job, directory, birth_run_v311, replay_births_v311, compact=_compact_births)


def birth_rows_v311(*, workers=2, trace_directory=None):
    """Run longest pairs first and restore canonical evidence order."""
    jobs = sorted(JOBS, key=lambda job: -job[-1])
    rows = _run_pairs(_job, jobs, workers, trace_directory)
    by_job = dict(zip(jobs, rows, strict=True))
    return [by_job[key] for key in JOBS]
