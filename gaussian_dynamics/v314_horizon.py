"""Seven-packet SOC growth with prospective, fixed-topology midpoint solves."""
from itertools import product
import math

import numpy as np

from .molecular_active_v306 import molecular_active_midpoint_step_v306
from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v309_moving import _grow, _model
from .v312_clock import TICKS, TIMES, _clock_path
from .v313_candidates import best_slot_v313
from .v313_joint import EPSILON, INITIAL, SOLVERS

TRACE_SCHEMA = "gnd-horizon-trace-v0.30.14-dev"
HORIZON_TICKS = 5
SHORTLIST = 2
# Convert the inherited instantaneous squared-defect tie tolerance to action units.
ACTION_TIE = 1e-14 * (HORIZON_TICKS / 1000)
POLICY = "horizon"
LONG_FIRST = "long_first"
LONG_TICKS = 30
POLICIES = (POLICY, LONG_FIRST)
JOBS = tuple(product(INITIAL, FRAMES, POLICIES, LEVELS))


def duration_ticks_v314(timing, tick):
    """A separate, exploratory policy changes only the first decision at zero."""
    return LONG_TICKS if timing == LONG_FIRST and tick == 0 else HORIZON_TICKS


def shortlist_v314(trials):
    """Rank admissible slots in greedy order with canonical near-ties."""
    eligible = [r for r in trials if r["reason"] in ("not_selected", "admitted")]
    slots = []
    while eligible and len(slots) < SHORTLIST:
        winner = best_slot_v313(eligible)
        slots.append(winner)
        eligible = [r for r in eligible if r["slot"] != winner]
    return slots


def targets_v314(tick, substeps, ticks=HORIZON_TICKS):
    """Use precisely the physical clock's target times, including floating endpoints."""
    return [float(t) for k in range(tick, tick+ticks)
            for t in np.linspace(TIMES[k], TIMES[k+1], 1+substeps//TICKS)[1:]]


def choose_v314(branches, ticks=HORIZON_TICKS):
    """Preserve the instantaneous winner within an absolute action tie."""
    if not branches or any(not math.isfinite(b["action"]) or b["action"] < 0 for b in branches):
        raise ValueError("invalid finite-horizon action")
    best = min(b["action"] for b in branches)
    return next(b["slot"] for b in branches if b["action"] <= best + ACTION_TIE * (ticks / HORIZON_TICKS))


def _preview(state, bridge, mask, targets, settings, slot):
    steps = []
    for end in targets:
        step = molecular_active_midpoint_step_v306(
            state, bridge, bridge.grid, end-state.time_au, active_shape_mask=mask,
            require_full_rank=True, settings=settings)
        steps.append(step.receipt)
        state = step.after
    # This is the weighted physical TDSE defect, not a nonlinear iteration residual.
    action = math.fsum(s["dt"] * s["midpoint_tdse_defect_norm"]**2 for s in steps)
    return dict(slot=slot, action=action, steps=steps)


def horizon_run_v314(case, frame, timing, substeps):
    """Branch only after all local guards. Advance neither live state nor clock in previews."""
    if case not in INITIAL or frame not in FRAMES or timing not in POLICIES:
        raise ValueError("unknown horizon experiment")
    if type(substeps) is not int or substeps not in LEVELS:
        raise ValueError("unsupported integration mesh")
    state, bridge = _model(case, frame, cases=INITIAL)
    settings = SOLVERS[case]
    forecasts = []

    def grow(parent, model, mask, used, *, required_slot):
        if required_slot is not None:
            raise ValueError("the horizon policy has no prescribed displacement")

        def select(choices):
            tick = TIMES.index(parent.time_au)
            slots = shortlist_v314([row for _, row in choices])
            if len(slots) != SHORTLIST:
                raise ValueError("incomplete eligible shortlist for matched previews")
            ticks = duration_ticks_v314(timing, tick)
            targets = targets_v314(tick, substeps, ticks)
            states = {row["slot"]: trial for trial, row in choices}
            branches = [_preview(states[s], model, [*mask, False], targets, settings, s) for s in slots]
            chosen = choose_v314(branches, ticks)
            forecasts.append(dict(tick=tick, branches=branches, selected=chosen))
            return chosen

        return _grow(parent, model, mask, used, select=select)

    prefix, tails = _clock_path(state, bridge, substeps, EPSILON, None, None,
                                paired=False, midpoint=settings, grow=grow)
    trace = dict(schema=TRACE_SCHEMA, case=case, frame=frame, timing=timing, substeps=substeps,
                 initial=list(INITIAL[case]), epsilon=EPSILON, operator=bridge.grid.fingerprint,
                 prefix=prefix, tails=tails, forecasts=forecasts)
    trace["fingerprint"] = stable_hash_v294(trace)
    return trace


def replay_horizon_v314(trace):
    """Repeat every physical step and every preview, including unchosen branches."""
    if trace.get("schema") != TRACE_SCHEMA or not _sealed(trace):
        raise ValueError("invalid horizon schema or fingerprint")
    rebuilt = horizon_run_v314(*(trace[k] for k in ("case", "frame", "timing", "substeps")))
    if rebuilt != trace:
        raise ValueError("finite-horizon trajectory replay mismatch")
    return rebuilt
