"""Forecast the two best eligible newborns only when their instantaneous gains are close."""
from itertools import product

from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v309_moving import _grow, _model
from .v312_clock import ORIGINAL, TIMES, _clock_path
from .v313_candidates import _finite
from .v313_joint import EPSILON, HOLDOUT_SOLVER, INITIAL, SOLVERS
from .v314_horizon import (LONG_TICKS, POLICIES, _preview, choose_v314, duration_ticks_v314,
                           shortlist_v314, targets_v314)

# Frozen from the previous four launches, before evaluating either new launch.
CUTOFF = 0.00125
GAIN_FLOOR = 1e-14
HOLDOUTS = {"moderate": (.20, -.40), "fast": (.20, -.80)}
CASES = {**INITIAL, **HOLDOUTS}
SETTINGS = {**SOLVERS, **dict.fromkeys(HOLDOUTS, HOLDOUT_SOLVER)}
SELECTIVE = "selective"
BASES = ("original_residual", "joint", *POLICIES)
ARMS = (*BASES, SELECTIVE)
JOBS = tuple(product(INITIAL, FRAMES, (SELECTIVE,), LEVELS)) + tuple(product(HOLDOUTS, FRAMES, ARMS, LEVELS))
TRACE_SCHEMA = "gnd-margin-trace-v0.30.15-dev"


def relative_gap_v315(a, b):
    """Canonical near-ties can place the numerically smaller score first."""
    if not all(_finite(x) and x >= 0 for x in (a, b)):
        raise ValueError("invalid local gain")
    return abs(a-b) / max(a, b, GAIN_FLOOR)


def screen_v315(policy, tick, trials):
    """Apply the same cutoff at every birth, including the one at zero."""
    if policy not in ARMS or type(tick) is not int or not 0 <= tick < len(TIMES)-1:
        raise ValueError("invalid forecast request")
    slots = shortlist_v314(trials)
    if not slots:
        raise ValueError("no admissible candidate")
    gains = {r["slot"]: r["predicted_gain"] for r in trials if r["slot"] in slots}
    gap = relative_gap_v315(*(gains[s] for s in slots)) if len(slots) == 2 else None
    ticks = 0
    if policy in POLICIES:
        if gap is None:
            raise ValueError("incomplete eligible shortlist for matched previews")
        ticks = duration_ticks_v314(policy, tick)
    elif policy == SELECTIVE and gap is not None and gap <= CUTOFF:
        ticks = min(LONG_TICKS, len(TIMES)-1-tick)
    return dict(tick=tick, slots=slots, gap=gap, ticks=ticks)


def margin_run_v315(case, frame, timing, substeps):
    """Keep live propagation separate from disposable previews and reference solutions."""
    if type(substeps) is not int or (case, frame, timing, substeps) not in JOBS:
        raise ValueError("unsupported margin experiment")
    return _forecast_run(case, frame, timing, substeps, cases=CASES, solvers=SETTINGS,
                         schema=TRACE_SCHEMA, screen=screen_v315)


def _forecast_run(case, frame, timing, substeps, *, cases, solvers, schema, screen, shape=None,
                  first_slot=None):
    state, bridge = _model(case, frame, cases=cases, shape=shape)
    settings = solvers[case]
    forecasts = []

    def grow(parent, model, mask, used, *, required_slot):
        if first_slot is not None and parent.time_au == 0:
            # Restrict the choice only after all twelve blocks have faced the same guards.
            return _grow(parent, model, mask, used, required_slot=first_slot)

        def select(choices):
            tick = TIMES.index(parent.time_au)
            decision = screen(timing, tick, [r for _, r in choices])
            slots, ticks = decision["slots"], decision["ticks"]
            if not ticks:
                return slots[0]
            targets = targets_v314(tick, substeps, ticks)
            states = {row["slot"]: trial for trial, row in choices}
            branches = [_preview(states[s], model, [*mask, False], targets, settings, s) for s in slots]
            winner = choose_v314(branches, ticks)
            forecasts.append(dict(tick=tick, selected=winner, branches=branches))
            return winner

        return _grow(parent, model, mask, used, required_slot=required_slot, select=select)

    prescribed = ORIGINAL if timing == "original_residual" else None
    selector = None if timing in ("original_residual", "joint") else grow
    prefix, tails = _clock_path(state, bridge, substeps, EPSILON, prescribed, None, paired=False,
                                midpoint=settings, grow=selector)
    trace = dict(schema=schema, case=case, frame=frame, timing=timing, substeps=substeps,
                 initial=list(cases[case]), epsilon=EPSILON, operator=bridge.grid.fingerprint,
                 cutoff=CUTOFF if timing == SELECTIVE else None, prefix=prefix, tails=tails,
                 forecasts=forecasts)
    if shape is not None:
        trace["shape"] = list(shape)
    trace["fingerprint"] = stable_hash_v294(trace)
    return trace


def replay_margin_v315(trace):
    if trace.get("schema") != TRACE_SCHEMA or not _sealed(trace):
        raise ValueError("invalid margin trace schema or fingerprint")
    rebuilt = margin_run_v315(*(trace[k] for k in ("case", "frame", "timing", "substeps")))
    if rebuilt != trace:
        raise ValueError("selective forecast replay mismatch")
    return rebuilt
