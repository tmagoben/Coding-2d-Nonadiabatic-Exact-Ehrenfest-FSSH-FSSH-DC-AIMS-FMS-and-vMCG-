"""Seven-packet timing experiment with paired, rank-guarded shape controls."""
from itertools import product

from .molecular_midpoint_v302 import MolecularMidpointSettingsV302
from .pre_ml_contract_v294 import stable_hash_v294
from .v308_reference import CASES
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v309_moving import TIMES, _checkpoint, _grow, _interval, _model

# Preassigned signed slots relative to the instantaneous parent. The original
# close-packed early dictionary does not support a full-rank first-child arm.
SLOTS = ("momentum:+1", "momentum:-3", "position:-3", "position:+3", "momentum:+3", "momentum:-2")
SCHEDULES = {"early": (0, 1, 2, 3, 4, 5), "delayed": (0, 8, 9, 10, 11, 12)}
FORK = 13
COUNT = len(SLOTS) + 1
ARMS = ("parent", "child")
JOBS = tuple(product(CASES, FRAMES, SCHEDULES, LEVELS))


def _advance(state, bridge, meta, end, substeps, *, midpoint=MolecularMidpointSettingsV302()):
    # Retain the unmodified eligibility audit. Its proposed mask is advisory:
    # the experiment holds every shape decision except the explicit fork.
    state, updated, record = _interval(state, bridge, meta, end, substeps, midpoint=midpoint)
    updated["active_shape_mask"] = meta["active_shape_mask"]
    record["proposal"] = record.pop("activation")
    return state, updated, record


def matched_run_v310(case, frame, timing, substeps):
    """Share the pre-intervention state exactly, including coefficient history."""
    if case not in CASES or frame not in FRAMES or timing not in SCHEDULES:
        raise ValueError("invalid matched SOC identity")
    if type(substeps) is not int or substeps < 1:
        raise ValueError("substeps must be a positive integer")
    return _run_pair(case, frame, timing, substeps, SCHEDULES[timing], SLOTS,
                     "gnd-matched-soc-trace-v0.30.10-dev")


def _run_pair(case, frame, timing, substeps, indices, slots, schema):
    """Shared seven-packet solver. Each experiment fixes its own plan before propagation."""
    state, bridge = _model(case, frame)
    meta = dict(packet_ids=["g000000"], packet_ages=[0], active_shape_mask=[True], next_packet_serial=1)
    schedule = dict(zip(indices, slots, strict=True))
    prefix, used = [], set()
    for i, end in enumerate(TIMES[:FORK+1]):
        record = {}
        if i:
            state, meta, record = _advance(state, bridge, meta, end, substeps)
        if i in schedule:
            slot = schedule[i]
            state, birth = _grow(state, bridge, meta["active_shape_mask"], used, required_slot=slot)
            if birth["selected"] != slot:
                raise ValueError(f"unmatched birth {slot} at {end}: {birth['trials']}")
            record["birth"] = birth
            used.add(slot)
            meta = _newborn_meta(meta)
        prefix.append(_checkpoint(state, meta, record))

    if state.ngaussian != COUNT or used != set(slots):
        raise ValueError("unmatched packet budget")
    tails = _activation_pair(state, bridge, meta, prefix[-1]["proposal"], TIMES[FORK+1:], substeps)
    trace = dict(schema=schema, case=case, frame=frame, timing=timing,
                 substeps=substeps, operator=bridge.grid.fingerprint, prefix=prefix, tails=tails)
    trace["fingerprint"] = stable_hash_v294(trace)
    return trace


def _newborn_meta(meta):
    serial = meta["next_packet_serial"]
    return dict(packet_ids=[*meta["packet_ids"], f"g{serial:06d}"],
                packet_ages=[*meta["packet_ages"], 0],
                active_shape_mask=[*meta["active_shape_mask"], False], next_packet_serial=serial+1)


def _activation_pair(state, bridge, meta, proposal, ends, substeps):
    # Stable ID order tests the first child against exactly the parent-only
    # mask. Never force a rejected activation or accept an additional shape.
    first = proposal["trials"][0]
    if (first["packet_id"] != meta["packet_ids"][1] or not first["activated"]
            or first["trial_metric_rank"] != 8*COUNT + 8):
        raise ValueError("first child did not qualify for the matched activation")
    return _continue_arms(state, bridge, meta, ends, substeps, ARMS)


def _continue_arms(state, bridge, meta, ends, substeps, arms, *, midpoint=MolecularMidpointSettingsV302()):
    tails = {}
    for arm in arms:
        mask = [True, arm == "child"] + [False]*(COUNT-2)
        current, info = state, dict(meta, active_shape_mask=mask)
        path = []
        for end in ends:
            current, info, record = _advance(current, bridge, info, end, substeps, midpoint=midpoint)
            path.append(_checkpoint(current, info, record))
        tails[arm] = dict(initial_mask=mask, path=path)
    return tails


def replay_matched_v310(trace):
    """Recompute both branches, including rejected candidates and dormant trials."""
    payload = dict(trace)
    if payload.pop("fingerprint", None) != stable_hash_v294(payload):
        raise ValueError("matched SOC fingerprint mismatch")
    rebuilt = matched_run_v310(*(trace[k] for k in ("case", "frame", "timing", "substeps")))
    if rebuilt != trace:
        raise ValueError("matched SOC replay mismatch")
    return rebuilt
