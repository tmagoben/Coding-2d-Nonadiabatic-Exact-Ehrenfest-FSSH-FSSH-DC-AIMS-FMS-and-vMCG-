"""Reconstruct seed admissions and bind the declared Gaussian to the live spinor."""
from functools import cache
from math import sqrt

import numpy as np

from .analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from .molecular_midpoint_v302 import _state_from_payload
from .v306_benchmark import _sealed
from .v309_moving import CFG
from .v310_benchmark import _record_pair, _run_pairs, _solver
from .v310_matched import COUNT
from .v313_archive import _identity
from .v313_benchmark import _history, _incomplete_metric
from .v313_joint import EPSILON
from .v314_steps import _valid_solve
from .v315_receipts import _compact_forecasts, decisions_v315, margin_history_v315
from .v316_receipts import audit_screen_v316
from .v317_archive import ARCHIVED
from .v317_seed import (CASES, HOLDOUTS, JOBS, LOCK, SEED, SETTINGS, SHAPES, TRACE_SCHEMA,
                        replay_seed_v317, seed_run_v317)


def audit_screen_v317(policy, tick, trials):
    """Keep the actual gain leader visible even when the seed rule overrides it."""
    return audit_screen_v316("joint" if policy == SEED else policy, tick, trials)


def _first_child_matches(row):
    # The first dormant packet retains its birth geometry all the way to the fork.
    q, p = CASES[row["case"]]
    width, chirp = SHAPES[row["case"]]
    kind, amount = row["births"][0]["winner"]["slot"].split(":")
    if kind == "momentum":
        p += int(amount)*sqrt(width)
    else:
        q += int(amount)/sqrt(width)
    state = row["fork"]
    return (state["width_matrices"][1] == [[width]] and state["chirp_matrices"][1] == [[chirp]]
            and abs(state["q"][1][0]-q) <= 1e-14 and abs(state["p"][1][0]-p) <= 1e-14)


def _rejected_activation(row):
    """A population veto precedes the trial solve and cannot report a measured rank."""
    trial = row["activation"]
    threshold = CFG.inherited.newborn_activation_population
    child = _state_from_payload(row["fork"]).coefficients[1]
    population = float(np.vdot(child, child).real)
    measured = trial["coefficient_norm_squared"]
    # _lifecycle already binds the reported population to this coefficient.
    if population >= threshold:
        return (measured >= threshold and _incomplete_metric(row)
                and type(trial["trial_metric_rank"]) is int
                and trial["projected_shape_rank"] == 4)
    unmeasured = ("projected_shape_rank", "projected_shape_condition", "projected_shape_cutoff",
                  "projected_shape_metric_spectrum", "shape_velocity_amplification",
                  "base_shape_speed", "trial_shape_speed", "trial_metric_rank", "trial_svd_residual")
    return (row["case"] in HOLDOUTS and 0 <= measured < threshold and trial["activated"] is False
            and trial["reason"] == "insufficient_coefficient_population"
            and all(trial[key] is None for key in unmeasured))


def seed_history_v317(row):
    """Verify the first admission against the lock and every later one against all survivors."""
    try:
        job = _identity(row)
        if type(job[-1]) is not int or (job not in JOBS and job not in ARCHIVED):
            return None
        if job in JOBS and (row["shape"] != list(SHAPES[row["case"]]) or row["cutoff"] is not None):
            return None
        if not _first_child_matches(row) or not _solver(row, arms=("parent",)):
            return None
        if row["timing"] != SEED:
            return margin_history_v315(row, screen=audit_screen_v317, cases=CASES, solvers=SETTINGS,
                                       activation_check=_rejected_activation)
        if row["forecasts"] != []:
            return None
        # None asks the original trial validator for the unconstrained argmax,
        # including the canonical near-tie rule and the empty-set veto.
        required = (LOCK,) + (None,)*(COUNT-2)
        history = _history(row, (EPSILON, required), cases=CASES, solvers=SETTINGS,
                           activation_check=_rejected_activation)
        if history is None:
            return None
        events = [(d["tick"], tuple(d["slots"]), d["ticks"], d["selected"])
                  for d in decisions_v315(row, screen=audit_screen_v317)]
        return history, events
    except (KeyError, TypeError, AttributeError, IndexError, ValueError, OverflowError):
        return None


@cache
def _gauge():
    return analytic_soc_fixture_v307()[3]


def _check_initial(trace):
    case = trace["case"]
    width, chirp = SHAPES[case]
    state = _state_from_payload(trace["prefix"][0]["after"])
    if (trace.get("shape") != [width, chirp] or trace.get("initial") != list(CASES[case])
            or (state.ngaussian, state.ndim, state.nstate) != (2, 1, 4)
            or state.time_au != 0 or (state.q[0, 0], state.p[0, 0]) != CASES[case]
            or not np.all(state.width_matrices == width) or not np.all(state.chirp_matrices == chirp)):
        raise ValueError("initial Gaussian differs from launch specification")
    parent = state.coefficients[0]
    if trace["frame"] == "moving":
        parent = _gauge().matrix(state.q[0]) @ parent
    if np.linalg.norm(parent - [1., 0., 0., 0.]) > 1e-13 or np.any(state.coefficients[1]):
        raise ValueError("expected a physical singlet and an empty child")


def _check_live(trace):
    """Check the prepared state and each midpoint before aggregation."""
    _check_initial(trace)
    for point in trace["prefix"][1:] + trace["tails"]["parent"]["path"]:
        for step in point["propagations"]:
            if (step["hamiltonian_fingerprint"] != trace["operator"] or not _valid_solve(step)
                    or step["dt"] != step["after"]["time_au"] - step["before"]["time_au"]
                    or type(step["iterations"]) is not int
                    or not 1 <= step["iterations"] <= SETTINGS[trace["case"]].maximum_iterations):
                raise ValueError("inconsistent live midpoint solve")


def compact_seed_v317(trace):
    """Bind the raw live and forecast states before discarding intermediate steps."""
    job = _identity(trace)
    if (trace.get("schema") != TRACE_SCHEMA or type(job[-1]) is not int
            or job not in JOBS or not _sealed(trace)):
        raise ValueError("invalid seed experiment trace")
    _check_live(trace)

    def history(row):
        return seed_history_v317(dict(row, shape=trace["shape"]))

    row = _compact_forecasts(trace, audit_screen_v317, SETTINGS, history)
    return dict(row, shape=trace["shape"])


def _job(job, directory):
    return _record_pair(job, directory, seed_run_v317, replay_seed_v317, compact=compact_seed_v317)


def seed_rows_v317(*, workers=2, trace_directory=None):
    jobs = sorted(JOBS, key=lambda j: -j[-1])
    rows = _run_pairs(_job, jobs, workers, trace_directory)
    lookup = dict(zip(jobs, rows, strict=True))
    return [lookup[j] for j in JOBS]
