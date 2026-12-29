"""Unpruned matched interventions on the v0.30.9 analytic SOC experiment.

A signed displacement specifies a geometry relative to the initial parent.
A blocked addition ends that arm. Never substitute another slot, change the
mask to force an admission, or count a partial trajectory as an endpoint.
"""
import json
from pathlib import Path

from .molecular_midpoint_v302 import _state_payload
from .pre_ml_contract_v294 import stable_hash_v294
from .v308_reference import CASES
from .v308_spatial import FRAMES
from .v309_moving import TIMES, _dictionary, _grow_from_candidates, _interval, _model

SCHEMA = "gnd-matched-soc-trace-v0.30.10-dev"
# Use both v309 birth sequences as controls. Extend the shorter one with
# the smallest unused positive momentum displacement for the eighth packet.
SEQUENCES = {
    "A": ("momentum:+1", "position:-1", "momentum:-1", "position:+1",
          "momentum:+2", "position:-2", "momentum:-2"),
    "B": ("momentum:+1", "position:+1", "position:-2", "momentum:-2",
          "momentum:-3", "position:-3", "momentum:+2"),
}
# The number following the underscore counts the parent as well.
SCHEDULES = {
    "early_8": (0, 1, 2, 3, 4, 5, 6),
    "early_7": (0, 1, 2, 3, 4, 5),
    "delayed_7": (0, 8, 9, 10, 11, 12),
    "delayed_7_active": (0, 8, 9, 10, 11, 12),
}


def run_control_v310(case, frame, sequence, arm, substeps):
    """Propagate without using reference endpoints or future decisions."""
    if case not in CASES or frame not in FRAMES or sequence not in SEQUENCES or arm not in SCHEDULES:
        raise ValueError("unknown matched SOC control")
    if type(substeps) is not int or substeps < 1:
        raise ValueError("substeps must be a positive integer")
    state, bridge = _model(case, frame)
    dictionary = dict(_dictionary(state, set()))
    plan = dict(zip(SCHEDULES[arm], SEQUENCES[sequence]))
    meta = dict(active_shape_mask=[True], packet_ids=["g000000"], packet_ages=[0], next_packet_serial=1)
    checkpoints = []
    for index, t in enumerate(TIMES):
        record = {}
        if index:
            incoming = meta["active_shape_mask"]
            state, meta, record = _interval(state, bridge, meta, t, substeps)
            # Preserve the native proposal, including passing proposals that
            # the parent-only intervention deliberately does not apply.
            if arm != "delayed_7_active":
                meta = dict(meta, active_shape_mask=incoming)
        record["applied_before_birth"] = meta["active_shape_mask"]
        blocked = False
        if index in plan:
            slot = plan[index]
            child = dictionary[slot]
            state, birth = _grow_from_candidates(
                state, bridge, meta["active_shape_mask"], [(slot, child)],
            )
            record["birth"] = dict(birth, requested=slot, geometry=child.as_dict())
            blocked = birth["selected"] is None
            if not blocked:
                serial = meta["next_packet_serial"]
                meta = dict(active_shape_mask=[*meta["active_shape_mask"], False],
                            packet_ids=[*meta["packet_ids"], f"g{serial:06d}"],
                            packet_ages=[*meta["packet_ages"], 0], next_packet_serial=serial+1)
        checkpoints.append(dict(record, time=t, state=_state_payload(state), metadata=meta))
        if blocked:
            break
    trace = dict(schema=SCHEMA, case=case, frame=frame, sequence=sequence, arm=arm, substeps=substeps,
                 operator=bridge.grid.fingerprint, checkpoints=checkpoints,
                 status="blocked" if blocked else "complete")
    trace["fingerprint"] = stable_hash_v294(trace)
    return trace


def replay_control_v310(trace):
    """Require identical proposals, decisions and physical propagation in the same runtime."""
    data = dict(trace)
    if data.pop("fingerprint", None) != stable_hash_v294(data) or data["schema"] != SCHEMA:
        raise ValueError("control receipt integrity mismatch")
    rebuilt = run_control_v310(*(data[key] for key in ("case", "frame", "sequence", "arm", "substeps")))
    if rebuilt != trace:
        raise ValueError("control replay diverged")
    return rebuilt


def generate_trace(job, directory=None):
    trace = run_control_v310(*job)
    encoded = json.dumps(trace, allow_nan=False, separators=(",", ":"), sort_keys=True)+"\n"
    if directory is not None:
        (Path(directory) / ("-".join(map(str, job))+".json")).write_text(encoded)
    replay_control_v310(json.loads(encoded))
    return trace
