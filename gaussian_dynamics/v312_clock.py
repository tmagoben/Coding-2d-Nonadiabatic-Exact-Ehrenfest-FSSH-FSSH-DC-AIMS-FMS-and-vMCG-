"""Causal, quadrature-weighted TDSE defect clock for the seven-packet SOC pair."""
from itertools import product
import math

from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v308_reference import CASES
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v309_moving import _checkpoint, _grow, _model
from .v310_benchmark import _compact, _record_pair, _run_pairs
from .v310_matched import COUNT, _activation_pair, _advance, _continue_arms, _newborn_meta
from .v311_births import CLOSER

# Keep dt = 0.005 / substeps. Decisions use a common physical mesh, including
# when a finer integration takes two or four midpoint steps per clock tick.
TIMES = tuple(i/1000 for i in range(81))
FORK = 65
TICKS = 5
THRESHOLDS = {"adaptive": 2e-5, "tight": 1e-5, "loose": 4e-5}
UNIFORM = (3, 6, 9, 13, 16)  # near-uniform, fixed before running the campaign
POLICIES = (*THRESHOLDS, "uniform")
JOBS = tuple(product(CASES, FRAMES, POLICIES, LEVELS))
# First six admitted slots from the v0.30.9 early trajectory. Its shapes
# only support a parent-only comparison under the strict activation gates.
ORIGINAL = ("momentum:+1", "position:-1", "momentum:-1", "position:+1", "momentum:+2", "position:-2")
ORIGINAL_POLICIES = {"original_fixed": None, "original_residual": 5e-6, "original_uniform": None}
ORIGINAL_JOBS = tuple(product(CASES, FRAMES, ORIGINAL_POLICIES, LEVELS))
FIXED_TICKS = {"uniform": UNIFORM, "original_fixed": (5, 10, 15, 20, 25),
               "original_uniform": (4, 8, 12, 17, 21)}
TRACE_SCHEMA = "gnd-residual-clock-trace-v0.30.12-dev"


def _increment(steps):
    values = []
    for step in steps:
        dt, defect = step["dt"], step["midpoint_tdse_defect_norm"]
        if (not math.isfinite(dt) or dt <= 0 or not math.isfinite(defect) or defect < 0):
            raise ValueError("invalid midpoint time or TDSE defect")
        values.append(dt * defect)
    if not values or not math.isclose(math.fsum(s["dt"] for s in steps), .001, rel_tol=0, abs_tol=1e-15):
        raise ValueError("incomplete residual clock interval")
    return math.fsum(values)


def _decision(tick, count, accumulated, epsilon, fixed_ticks=UNIFORM):
    if count >= COUNT or tick >= FORK:
        return False
    if epsilon is None:
        return tick in fixed_ticks
    return accumulated > epsilon


def clock_run_v312(case, frame, timing, substeps, *, epsilon=None):
    """Use the shared initial inclusion, then decide each search from the past only.

    A failed search leaves the integrator and residual budget untouched. If
    seven packets cannot be matched by the fork, reject the comparison.
    """
    if case not in CASES or frame not in FRAMES or timing not in (*POLICIES, *ORIGINAL_POLICIES):
        raise ValueError("invalid residual experiment identity")
    if type(substeps) is not int or substeps < TICKS or substeps % TICKS:
        raise ValueError("substeps must be a positive multiple of five")
    if epsilon is None:
        epsilon = ORIGINAL_POLICIES.get(timing, THRESHOLDS.get(timing))
    elif (timing in FIXED_TICKS or type(epsilon) not in (int, float)
          or not math.isfinite(epsilon) or epsilon <= 0):
        raise ValueError("expected a finite, positive adaptive threshold")
    historical = timing in ORIGINAL_POLICIES
    slots = ORIGINAL if historical else CLOSER
    state, bridge = _model(case, frame)
    prefix, tails = _clock_path(state, bridge, substeps, epsilon, slots, FIXED_TICKS.get(timing),
                                paired=not historical)
    trace = dict(schema=TRACE_SCHEMA, case=case, frame=frame, timing=timing, substeps=substeps,
                 epsilon=epsilon, operator=bridge.grid.fingerprint, prefix=prefix, tails=tails)
    trace["fingerprint"] = stable_hash_v294(trace)
    return trace


def _clock_path(state, bridge, substeps, epsilon, slots, fixed_ticks, *, paired, midpoint=None, grow=None):
    """Share the physical clock and admission rules. None lets the oracle rank all slots."""
    if paired and midpoint is not None:
        raise ValueError("the historical activation pair requires the original solver settings")
    if grow is None:
        grow = _grow
    options = {} if midpoint is None else dict(midpoint=midpoint)
    meta = dict(packet_ids=["g000000"], packet_ages=[0], active_shape_mask=[True], next_packet_serial=1)
    state, initial = grow(state, bridge, [True], set(), required_slot=slots[0] if slots else None)
    if initial["selected"] is None or (slots and initial["selected"] != slots[0]):
        raise ValueError("initial birth rejected")
    meta = _newborn_meta(meta)
    prefix = [_checkpoint(state, meta, dict(birth=initial))]
    used = {initial["selected"]}
    eta = 0.
    n = substeps // TICKS
    for tick, end in enumerate(TIMES[1:FORK+1], 1):
        state, meta, record = _advance(state, bridge, meta, end, n, **options)
        increment = _increment(record["propagations"])
        trial_eta = eta + increment
        search = _decision(tick, state.ngaussian, trial_eta, epsilon, fixed_ticks)
        if search:
            slot = slots[len(used)] if slots else None
            state, result = grow(state, bridge, meta["active_shape_mask"], used, required_slot=slot)
            if result["selected"] is None:
                record["veto"] = result
            elif result["selected"] in used or (slot is not None and result["selected"] != slot):
                raise ValueError("unexpected displacement")
            else:
                used.add(result["selected"])
                meta = _newborn_meta(meta)
                record["birth"] = result
        eta = 0. if "birth" in record else trial_eta
        record["clock"] = dict(increment=increment, accumulated=trial_eta, search=search, remaining=eta)
        prefix.append(_checkpoint(state, meta, record))

    if state.ngaussian != COUNT or len(used) != COUNT-1 or (slots and used != set(slots)):
        raise ValueError("unmatched packet count at fork; no forced births")
    if not paired:
        tails = _continue_arms(state, bridge, meta, TIMES[FORK+1:], n, ("parent",), **options)
    else:
        tails = _activation_pair(state, bridge, meta, prefix[-1]["proposal"], TIMES[FORK+1:], n)
    return prefix, tails


def replay_clock_v312(trace):
    if trace.get("schema") != TRACE_SCHEMA or not _sealed(trace):
        raise ValueError("clock trace schema or fingerprint mismatch")
    rebuilt = clock_run_v312(*(trace[k] for k in ("case", "frame", "timing", "substeps")),
                             epsilon=trace["epsilon"])
    if rebuilt != trace:
        raise ValueError("residual clock replay mismatch")
    return rebuilt


def _compact_clock(trace, *, fixed_ticks=None):
    if fixed_ticks is None:
        fixed_ticks = FIXED_TICKS.get(trace["timing"])
    row = _compact(trace, times=TIMES, fork_index=FORK, ticks_per_interval=TICKS)
    increments, vetoes = [], []
    eta, count = 0., 2
    for i, cp in enumerate(trace["prefix"][1:], 1):
        delta = _increment(cp["propagations"])
        eta += delta
        due = _decision(i, count, eta, trace["epsilon"], fixed_ticks)
        birth = "birth" in cp
        if (int(birth) + int("veto" in cp) != int(due)
                or cp["clock"] != dict(increment=delta, accumulated=eta, search=due,
                                       remaining=0. if birth else eta)):
            raise ValueError("residual clock disagrees with microsteps or admission")
        if birth:
            count += 1
            eta = 0.
        increments.append(delta)
        if "veto" in cp:
            vetoes.append(i)
    return dict(row, epsilon=trace["epsilon"], increments=increments, vetoes=vetoes)


def _job(job, directory):
    return _record_pair(job, directory, clock_run_v312, replay_clock_v312, compact=_compact_clock)


def clock_rows_v312(*, workers=2, trace_directory=None):
    all_jobs = JOBS + ORIGINAL_JOBS
    jobs = sorted(all_jobs, key=lambda j: -j[-1])
    rows = _run_pairs(_job, jobs, workers, trace_directory)
    lookup = dict(zip(jobs, rows, strict=True))
    return [lookup[job] for job in all_jobs]
