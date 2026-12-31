"""Offline candidate audit for v0.30.13. No model training or certification."""
import json
import math
from pathlib import Path

from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v313_candidates import best_slot_v313, validate_trials_v313
from .v313_joint import HOLDOUTS, INITIAL, JOBS, PLANS, TRACE_SCHEMA, _compact_joint


def _features(state, count, slot):
    """Distances use the parent width as the phase-space scale in 1D."""
    width = state["width_matrices"][0][0][0]
    root = math.sqrt(width)
    q, p = state["q"][0][0], state["p"][0][0]
    kind, step = slot.split(":")
    dq = float(step)/root if kind == "position" else 0.
    dp = float(step)*root if kind == "momentum" else 0.
    distance = min(math.hypot(root*(q + dq - state["q"][i][0]),
                              (p + dp - state["p"][i][0])/root) for i in range(count))
    return dict(packet_count=count, parent_width=width, parent_chirp=state["chirp_matrices"][0][0][0],
                scaled_dq_squared=width*dq*dq, scaled_dp_squared=dp*dp/width,
                dq_dot_p=dq*p, dp_dot_p_over_width=dp*p/width, nearest_scaled_distance=distance)


def candidate_examples_v313(trace):
    """Yield all trials, including vetoes. Keep every variant of a launch together."""
    if trace.get("schema") != TRACE_SCHEMA or not _sealed(trace):
        raise ValueError("invalid joint trace schema or fingerprint")
    case, frame, timing, n = (trace[k] for k in ("case", "frame", "timing", "substeps"))
    if (case, frame, timing, n) not in JOBS or trace["initial"] != list(INITIAL[case]):
        raise ValueError("invalid launch identity")
    first = trace["prefix"][0]["after"]
    if [first["q"][0][0], first["p"][0][0]] != trace["initial"]:
        raise ValueError("launch does not match initial parent")
    metadata = dict(case=case, initial=list(INITIAL[case]), frame=frame, timing=timing, substeps=n,
                    trace_fingerprint=trace["fingerprint"], trajectory_group_id=stable_hash_v294(INITIAL[case]),
                    split="test_only" if case in HOLDOUTS else "development")
    slots, used = PLANS[timing][1], set()
    for tick, cp in enumerate(trace["prefix"]):
        attempt = cp.get("birth", cp.get("veto"))
        if attempt is None:
            continue
        if not validate_trials_v313(attempt, used, slots[len(used)] if slots else None):
            raise ValueError("invalid candidate search")
        # The initial inclusion leaves the parent unchanged. Never inspect its
        # appended child. Later decisions use the last pre-birth midpoint output.
        state = cp["propagations"][-1]["after"] if tick else first
        count = len(state["q"]) if tick else 1
        if count != 1 + len(used):
            raise ValueError("invalid pre-decision packet count")
        best = best_slot_v313([t for t in attempt["trials"] if t["reason"] in ("admitted", "not_selected")])
        for trial in attempt["trials"]:
            slot, reason = trial["slot"], trial["reason"]
            yield dict(metadata=dict(metadata, tick=tick, slot=slot), training_eligible=False,
                       features=_features(state, count, slot),
                       labels=dict(eligible=reason in ("admitted", "not_selected"),
                                   selected=slot == attempt["selected"], oracle_best=slot == best, reason=reason,
                                   predicted_gain=trial.get("predicted_gain"),
                                   measured_gain=trial.get("measured_gain")))
        if attempt["selected"] is not None:
            used.add(attempt["selected"])


def write_candidate_audit_v313(report, directory, output):
    """Export only from the trace set bound to a passing, rescored campaign.

    This is an offline consistency check. Full replay occurs at simulation time.
    """
    if not report["passed"] or not all(report["gates"].values()):
        raise ValueError("cannot export failed campaign")
    records = []
    for row, job in zip(report["rows"], JOBS, strict=True):
        trace = json.loads((Path(directory) / ("-".join(map(str, job))+".json")).read_text())
        if (not _sealed(row) or row["replayed"] is not True
                or tuple(trace[k] for k in ("case", "frame", "timing", "substeps")) != job
                or trace["fingerprint"] != row["trace_fingerprint"]):
            raise ValueError("trace does not match campaign")
        records.extend(candidate_examples_v313(trace))
        if any(row[k] != v for k, v in _compact_joint(trace).items()):
            raise ValueError("trace differs from compact evidence")
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x") as fp:
        for record in records:
            fp.write(json.dumps(record, allow_nan=False, sort_keys=True, separators=(",", ":"))+"\n")
    return len(records)
