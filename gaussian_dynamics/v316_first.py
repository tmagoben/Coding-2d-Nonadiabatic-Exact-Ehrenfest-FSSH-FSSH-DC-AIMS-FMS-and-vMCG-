"""Allocate one two-candidate forecast to the initial SOC birth."""
from itertools import product

from .v306_benchmark import _sealed
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v313_joint import HOLDOUT_SOLVER
from .v314_horizon import LONG_TICKS, SHORTLIST
from .v315_margin import (ARMS as BASES, CASES as INHERITED, SETTINGS as PRIOR_SETTINGS,
                          _forecast_run, screen_v315)

FIRST = "first_only"
ARMS = (*BASES, FIRST)
# A new matched pair. Reverse the momentum while keeping the centre and kinetic energy fixed.
HOLDOUTS = {"left": (-.35, -.75), "right": (-.35, .75)}
CASES = {**INHERITED, **HOLDOUTS}
SETTINGS = {**PRIOR_SETTINGS, **dict.fromkeys(HOLDOUTS, HOLDOUT_SOLVER)}
JOBS = tuple(product(INHERITED, FRAMES, (FIRST,), LEVELS)) + tuple(product(HOLDOUTS, FRAMES, ARMS, LEVELS))
TRACE_SCHEMA = "gnd-first-birth-trace-v0.30.16-dev"


def screen_v316(policy, tick, trials):
    """Use the greedy rule at every later birth, even for an exact gain tie."""
    if policy != FIRST:
        return screen_v315(policy, tick, trials)
    decision = screen_v315("joint", tick, trials)
    if tick == 0:
        if len(decision["slots"]) != SHORTLIST:
            raise ValueError("two admissible candidates required for the initial forecast")
        decision["ticks"] = LONG_TICKS
    return decision


def first_run_v316(case, frame, timing, substeps):
    if type(substeps) is not int or (case, frame, timing, substeps) not in JOBS:
        raise ValueError("unsupported first-birth experiment")
    return _forecast_run(case, frame, timing, substeps, cases=CASES, solvers=SETTINGS,
                         schema=TRACE_SCHEMA, screen=screen_v316)


def replay_first_v316(trace):
    if trace.get("schema") != TRACE_SCHEMA or not _sealed(trace):
        raise ValueError("invalid first-birth trace schema or fingerprint")
    rebuilt = first_run_v316(*(trace[k] for k in ("case", "frame", "timing", "substeps")))
    if rebuilt != trace:
        raise ValueError("first-birth forecast replay mismatch")
    return rebuilt
