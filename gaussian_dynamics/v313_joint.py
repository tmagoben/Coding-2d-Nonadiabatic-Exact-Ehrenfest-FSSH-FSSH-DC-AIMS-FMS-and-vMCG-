"""Factorial SOC experiment with online, whole-spinor displacement selection."""
from dataclasses import asdict
from itertools import product
import math

from .molecular_midpoint_v302 import MolecularMidpointSettingsV302
from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v308_reference import CASES
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v309_moving import _model
from .v310_benchmark import _record_pair, _run_pairs
from .v312_clock import FIXED_TICKS, ORIGINAL, ORIGINAL_POLICIES, _clock_path, _compact_clock

HOLDOUTS = {"reverse": (.40, -.55), "incident": (-.45, .95)}
INITIAL = {**CASES, **HOLDOUTS}
# Retain the archived solver on the two historical cases. The faster new
# launch exposed inconsistent midpoint stopping across frames. Solve both
# new cases more tightly on every arm and level, with the same physical gates.
HOLDOUT_SOLVER = MolecularMidpointSettingsV302(absolute_tolerance=1e-12, relative_tolerance=1e-11)
SOLVERS = {k: HOLDOUT_SOLVER if k in HOLDOUTS else MolecularMidpointSettingsV302() for k in INITIAL}
EPSILON = ORIGINAL_POLICIES["original_residual"]
FIXED = FIXED_TICKS["original_uniform"]
# (threshold, displacement sequence). None means fixed time in column one
# and unrestricted choice among remaining admissible slots in column two.
PLANS = {
    "original_uniform": (None, ORIGINAL),
    "original_residual": (EPSILON, ORIGINAL),
    "ranked": (None, None),
    "joint": (EPSILON, None),
}
JOBS = tuple(product(INITIAL, FRAMES, PLANS, LEVELS))
TRACE_SCHEMA = "gnd-joint-spawn-trace-v0.30.13-dev"


def joint_run_v313(case, frame, timing, substeps):
    """Choose even the zero-time displacement online in the ranked arms."""
    if case not in INITIAL or frame not in FRAMES or timing not in PLANS:
        raise ValueError("unknown joint experiment")
    if type(substeps) is not int or substeps not in LEVELS:
        raise ValueError("unsupported integration mesh")
    epsilon, slots = PLANS[timing]
    state, bridge = _model(case, frame, cases=INITIAL)
    prefix, tails = _clock_path(state, bridge, substeps, epsilon, slots, FIXED, paired=False,
                                midpoint=SOLVERS[case])
    trace = dict(schema=TRACE_SCHEMA, case=case, frame=frame, timing=timing, substeps=substeps,
                 initial=list(INITIAL[case]), epsilon=epsilon, operator=bridge.grid.fingerprint,
                 prefix=prefix, tails=tails)
    trace["fingerprint"] = stable_hash_v294(trace)
    return trace


def replay_joint_v313(trace):
    if trace.get("schema") != TRACE_SCHEMA or not _sealed(trace):
        raise ValueError("joint trace schema or fingerprint mismatch")
    rebuilt = joint_run_v313(*(trace[k] for k in ("case", "frame", "timing", "substeps")))
    if rebuilt != trace:
        raise ValueError("joint trajectory replay mismatch")
    return rebuilt


def _compact_joint(trace, *, solvers=SOLVERS, fixed_ticks=FIXED):
    row = _compact_clock(trace, fixed_ticks=fixed_ticks)
    expected = asdict(solvers[trace["case"]])
    path = trace["prefix"][1:] + trace["tails"]["parent"]["path"]
    if any(step["settings"] != expected for cp in path for step in cp["propagations"]):
        raise ValueError("inconsistent midpoint solver across the trajectory")
    attempts = [dict(tick=tick, attempt=cp[key])
                for tick, cp in enumerate(trace["prefix"]) for key in ("birth", "veto") if key in cp]
    # The solver ranks a signed offset in instantaneous parent-width units.
    # Check the physical inclusion independently of the candidate receipt.
    for cp in trace["prefix"]:
        if "birth" not in cp:
            continue
        state = cp["after"]
        kind, step = cp["birth"]["selected"].split(":")
        root = math.sqrt(state["width_matrices"][0][0][0])
        dq = int(step)/root if kind == "position" else 0.
        dp = int(step)*root if kind == "momentum" else 0.
        if (any(state[key][-1] != state[key][0] for key in ("width_matrices", "chirp_matrices"))
                or abs(state["q"][-1][0]-state["q"][0][0]-dq) > 1e-14
                or abs(state["p"][-1][0]-state["p"][0][0]-dp) > 1e-14):
            raise ValueError("newborn geometry differs from selected slot")
    first = trace["prefix"][0]["after"]
    if [first["q"][0][0], first["p"][0][0]] != trace["initial"]:
        raise ValueError("wrong initial centre or momentum")
    return dict(row, initial=trace["initial"], attempts=attempts, midpoint_settings=expected)


def _job(job, directory):
    return _record_pair(job, directory, joint_run_v313, replay_joint_v313, compact=_compact_joint)


def joint_rows_v313(*, workers=2, trace_directory=None):
    jobs = sorted(JOBS, key=lambda j: -j[-1])
    rows = _run_pairs(_job, jobs, workers, trace_directory)
    lookup = dict(zip(jobs, rows, strict=True))
    return [lookup[j] for j in JOBS]
