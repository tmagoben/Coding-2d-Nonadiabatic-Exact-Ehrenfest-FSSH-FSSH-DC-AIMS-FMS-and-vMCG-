"""Post hoc timing intervention on the chirped left-moving launch.

Complete the two missing cells of the first-sign by final-birth-time table.
The two observed paths remain the diagonal. Never feed this into the policy.
"""
from itertools import product

from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v309_moving import _grow, _model
from .v310_benchmark import _record_pair, _run_pairs, _solver
from .v310_matched import COUNT
from .v312_clock import _clock_path
from .v313_archive import _identity
from .v313_benchmark import _history
from .v313_joint import _compact_joint
from .v317_receipts import _check_live, _first_child_matches, _rejected_activation
from .v317_seed import CASES, FIRST, FRAMES, LEVELS, LOCK, SEED, SETTINGS, SHAPES

CASE = "chirp_left"
NEGATIVE = "momentum:-1"
EARLY, LATE = (1, 3, 7, 17, 34), (1, 3, 7, 17, 35)
PLUS_LATE, MINUS_EARLY = "plus_late", "minus_early"
INTERVENTIONS = {PLUS_LATE: (LOCK, LATE), MINUS_EARLY: (NEGATIVE, EARLY)}
CELLS = {SEED: (LOCK, EARLY), FIRST: (NEGATIVE, LATE), **INTERVENTIONS}
CROSS_JOBS = tuple(product((CASE,), FRAMES, INTERVENTIONS, LEVELS))
SCHEMA = "gnd-seed-cross-v0.30.17-dev"


def cross_run_v317(case, frame, timing, substeps):
    if type(substeps) is not int or (case, frame, timing, substeps) not in CROSS_JOBS:
        raise ValueError("unsupported timing intervention")
    slot, ticks = INTERVENTIONS[timing]
    state, bridge = _model(case, frame, cases=CASES, shape=SHAPES[case])

    def grow(parent, model, mask, used, *, required_slot):
        return _grow(parent, model, mask, used, required_slot=slot if not used else None)

    prefix, tails = _clock_path(state, bridge, substeps, None, None, ticks,
                                paired=False, midpoint=SETTINGS[case], grow=grow)
    trace = dict(schema=SCHEMA, case=case, frame=frame, timing=timing, substeps=substeps,
                 initial=list(CASES[case]), shape=list(SHAPES[case]), epsilon=None,
                 operator=bridge.grid.fingerprint, prefix=prefix, tails=tails, forecasts=[])
    trace["fingerprint"] = stable_hash_v294(trace)
    return trace


def replay_cross_v317(trace):
    if trace.get("schema") != SCHEMA or not _sealed(trace) or cross_run_v317(*_identity(trace)) != trace:
        raise ValueError("timing intervention replay mismatch")


def cross_history_v317(row):
    try:
        if (_identity(row) not in CROSS_JOBS or type(row["substeps"]) is not int
                or row["shape"] != list(SHAPES[CASE]) or row["forecasts"] != []
                or not _first_child_matches(row) or not _solver(row, arms=("parent",))):
            return None
        slot, ticks = INTERVENTIONS[row["timing"]]
        return _history(row, (None, (slot,)+(None,)*(COUNT-2)), cases=CASES, solvers=SETTINGS,
                        fixed_ticks=ticks, activation_check=_rejected_activation)
    except (KeyError, IndexError, TypeError, ValueError, AttributeError, OverflowError):
        return None


def compact_cross_v317(trace):
    job = _identity(trace)
    if (trace.get("schema") != SCHEMA or type(job[-1]) is not int or job not in CROSS_JOBS
            or trace["forecasts"] != [] or not _sealed(trace)):
        raise ValueError("invalid timing intervention trace")
    _check_live(trace)
    row = _compact_joint(trace, solvers=SETTINGS, fixed_ticks=INTERVENTIONS[job[2]][1])
    row.update(shape=trace["shape"], forecasts=[])
    if cross_history_v317(row) is None:
        raise ValueError("invalid timing intervention history")
    return row


def _job(job, directory):
    return _record_pair(job, directory, cross_run_v317, replay_cross_v317, compact=compact_cross_v317)


def cross_rows_v317(*, workers=2, trace_directory=None):
    return _run_pairs(_job, CROSS_JOBS, workers, trace_directory)
