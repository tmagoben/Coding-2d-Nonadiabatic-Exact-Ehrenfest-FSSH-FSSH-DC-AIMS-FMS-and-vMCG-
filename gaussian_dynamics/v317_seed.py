"""Test one prescribed initial momentum offset with causal greedy growth thereafter."""
from dataclasses import replace
from itertools import product

from .v306_benchmark import _sealed
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v313_joint import HOLDOUT_SOLVER
from .v315_margin import _forecast_run
from .v316_first import CASES as INHERITED, FIRST, SETTINGS as PRIOR_SETTINGS, screen_v316

SEED = "seed_first"
LOCK = "momentum:+1"
BASES = (FIRST, "joint", "original_residual")
ARMS = (*BASES, SEED)
# Three paired perturbations of v316 left/right, one factor at a time.
DEFAULT = (1.1, .08)
PERTURBATIONS = {"width": (.75, .90, .08), "chirp": (.75, 1.1, -.25),
                 "speed": (1.10, 1.1, .08)}
HOLDOUTS = {f"{factor}_{side}": (-.35, sign*speed)
            for factor, (speed, _, _) in PERTURBATIONS.items()
            for side, sign in (("left", -1), ("right", 1))}
SHAPES = {**dict.fromkeys(INHERITED, DEFAULT),
          **{case: PERTURBATIONS[case.split("_")[0]][1:] for case in HOLDOUTS}}
CASES = {**INHERITED, **HOLDOUTS}
# The wider pair showed inconsistent stopping at the finest time step.
# Tighten both sides, all policies, frames and levels together.
WIDTH_SOLVER = replace(HOLDOUT_SOLVER, absolute_tolerance=1e-13, relative_tolerance=1e-12)
SETTINGS = {**PRIOR_SETTINGS, **{case: WIDTH_SOLVER if case.startswith("width_") else HOLDOUT_SOLVER
                               for case in HOLDOUTS}}
JOBS = tuple(product(INHERITED, FRAMES, (SEED,), LEVELS)) + tuple(product(HOLDOUTS, FRAMES, ARMS, LEVELS))
TRACE_SCHEMA = "gnd-seed-trace-v0.30.17-dev"


def screen_v317(policy, tick, trials):
    """The prescribed first slot is passed separately to the guarded birth routine."""
    return screen_v316("joint" if policy == SEED else policy, tick, trials)


def seed_run_v317(case, frame, timing, substeps):
    if type(substeps) is not int or (case, frame, timing, substeps) not in JOBS:
        raise ValueError("unsupported seed experiment")
    return _forecast_run(case, frame, timing, substeps, cases=CASES, solvers=SETTINGS,
                         schema=TRACE_SCHEMA, screen=screen_v317, shape=SHAPES[case],
                         first_slot=LOCK if timing == SEED else None)


def replay_seed_v317(trace):
    if trace.get("schema") != TRACE_SCHEMA or not _sealed(trace):
        raise ValueError("invalid seed trace schema or fingerprint")
    rebuilt = seed_run_v317(*(trace[k] for k in ("case", "frame", "timing", "substeps")))
    if rebuilt != trace:
        raise ValueError("seed trajectory replay mismatch")
    return rebuilt
