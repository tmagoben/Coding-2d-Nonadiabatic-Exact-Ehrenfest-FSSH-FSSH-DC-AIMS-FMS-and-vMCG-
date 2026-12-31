"""Exploratory sensitivity of the first reverse choice, isolated from live spawning."""
from itertools import product
import json
import math
from pathlib import Path

from .molecular_midpoint_v302 import _state_payload
from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v309_moving import _append, _dictionary, _grow, _model
from .v312_clock import TIMES, TICKS
from .v313_joint import INITIAL, SOLVERS
from .v314_horizon import (ACTION_TIE, HORIZON_TICKS, POLICIES, _preview, duration_ticks_v314,
                           shortlist_v314, targets_v314)
from .v314_steps import compact_steps_v314

SWEEP_JOBS = tuple(product(FRAMES, LEVELS))
FINALISTS = ("momentum:-1", "momentum:+1")


def _targets(n):
    return [t for k in range(0, len(TIMES)-1, HORIZON_TICKS) for t in targets_v314(k, n)]


def _first_pair(frame, n):
    """No further births. Both hypothetical two-packet systems propagate to T."""
    parent, bridge = _model("reverse", frame, cases=INITIAL)
    cfg = SOLVERS["reverse"]
    targets = _targets(n)
    branches = []

    def compare(choices):
        slots = shortlist_v314([r for _, r in choices])
        if tuple(slots) != FINALISTS:
            raise ValueError("unexpected initial reverse finalists")
        states = {r["slot"]: s for s, r in choices}
        for slot in slots:
            branch = _preview(states[slot], bridge, [True, False], targets, cfg, slot)
            branches.append(branch)
        return slots[0]

    _grow(parent, bridge, [True], set(), select=compare)
    if len(branches) != 2:
        raise ValueError("missing reverse finalists")
    result = dict(case="reverse", frame=frame, substeps=n, branches=branches)
    result["fingerprint"] = stable_hash_v294(result)
    return result


def _curve(branch, n):
    terms = [s["dt"]*s["midpoint_tdse_defect_norm"]**2 for s in branch["steps"]]
    stride = n//TICKS
    values = [math.fsum(terms[:stop]) for stop in range(stride, len(terms)+1, stride)]
    if len(values) != len(TIMES)-1 or values[-1] != branch["action"]:
        raise ValueError("incomplete horizon curve")
    return values


def sweep_job_v314(job, directory):
    frame, n = job
    trace = _first_pair(frame, n)
    serialized = json.dumps(trace, sort_keys=True, allow_nan=False, separators=(",", ":"))+"\n"
    if _first_pair(frame, n) != json.loads(serialized):
        raise ValueError("reverse sensitivity replay mismatch")
    if directory is not None:
        (Path(directory) / f"reverse-{frame}-sweep-{n}.json").write_text(serialized)
    row = dict(sweep_summary_v314(trace), replayed=True)
    row["fingerprint"] = stable_hash_v294(row)
    return row


def sweep_summary_v314(trace):
    """Bind the cumulative action at each tick to the full diagnostic trace."""
    n = trace["substeps"]
    if (trace["case"] != "reverse" or type(n) is not int or (trace["frame"], n) not in SWEEP_JOBS
            or not _sealed(trace) or tuple(b["slot"] for b in trace["branches"]) != FINALISTS):
        raise ValueError("invalid sweep receipt")
    parent, bridge = _model("reverse", trace["frame"], cases=INITIAL)
    children = dict(_dictionary(parent, set()))
    for branch in trace["branches"]:
        start = _state_payload(_append(parent, children[branch["slot"]]))
        compact_steps_v314(branch["steps"], start, [True, False], _targets(n),
                           SOLVERS["reverse"], bridge.grid.fingerprint)
        if branch["steps"][0]["bridge_fingerprint"] != bridge.bridge_fingerprint:
            raise ValueError("incorrect sweep bridge")
    return dict(frame=trace["frame"], substeps=n, trace_fingerprint=trace["fingerprint"],
                curves={b["slot"]: _curve(b, n) for b in trace["branches"]})


def sensitivity_v314(sweeps, rows):
    """Record all crossings, including a missing or a mesh-dependent crossover."""
    if tuple((s["frame"], s["substeps"]) for s in sweeps) != SWEEP_JOBS:
        raise ValueError("missing or unordered reverse sweep")
    controls = {(r["frame"], r["substeps"], r["timing"]): r for r in rows if r["case"] == "reverse"}
    crossings, curves = {}, {}
    for sweep in sweeps:
        frame, n = sweep["frame"], sweep["substeps"]
        paths = sweep["curves"]
        if (not _sealed(sweep) or sweep["replayed"] is not True
                or set(paths) != set(FINALISTS)
                or any(len(path) != len(TIMES)-1 or not all(math.isfinite(b) and b >= a
                       for a, b in zip([0., *path[:-1]], path)) for path in paths.values())):
            raise ValueError("invalid reverse sweep")
        curves[frame, n] = paths
        for name in POLICIES:
            tick = duration_ticks_v314(name, 0)
            first = controls[frame, n, name]["forecasts"][0]
            if (first["tick"] != 0 or {b["slot"]: b["action"] for b in first["branches"]}
                    != {s: v[tick-1] for s, v in paths.items()}):
                raise ValueError("sweep disagrees with first live forecast")
        winners = [p + ACTION_TIE*(i/HORIZON_TICKS) < m for i, (m, p) in enumerate(zip(
            paths["momentum:-1"], paths["momentum:+1"], strict=True), 1)]
        crossings[f"{frame}-{n}"] = [i for i, (a, b) in enumerate(zip(
            [False, *winners[:-1]], winners), 1) if a != b]
    gap = max(abs(x-y)*HORIZON_TICKS/i for n in LEVELS for key in curves["fixed", n]
              for i, (x, y) in enumerate(zip(curves["fixed", n][key], curves["moving", n][key]), 1))
    matched = len({tuple(v) for v in crossings.values()}) == 1
    return dict(rows=sweeps, case="reverse", packets=2, times=list(TIMES[1:]), switches=crossings,
                matched=matched, max_gap_per_five_ticks=gap, passed=gap <= 1e-14 and matched)
