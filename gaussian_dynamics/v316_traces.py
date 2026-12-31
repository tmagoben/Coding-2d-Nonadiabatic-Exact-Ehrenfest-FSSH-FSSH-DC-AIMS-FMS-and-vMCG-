"""Compare raw first-only and long-first paths against rescored trace identities."""
from itertools import product
import json
from pathlib import Path

from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v313_joint import _compact_joint
from .v314_horizon import LONG_FIRST
from .v314_receipts import compact_horizon_v314
from .v314_steps import _valid_solve
from .v315_receipts import compact_margin_v315
from .v316_archive import ARCHIVED, check_archive_v316
from .v316_first import CASES, FIRST, FRAMES, INHERITED, LEVELS
from .v316_precision import DEFECT_LIMIT, FIELD_LIMIT, field_gap


def _load(directory, job, expected):
    path = Path(directory) / ("-".join(map(str, job)) + ".json")
    trace = json.loads(path.read_text())
    keys = ("case", "frame", "timing", "substeps")
    if (not isinstance(trace, dict) or type(trace.get("substeps")) is not int
            or tuple(trace.get(k) for k in keys) != job
            or trace.get("fingerprint") != expected or not _sealed(trace)):
        raise ValueError(f"trace identity or fingerprint mismatch in {path.name}")
    return trace


def _canonical(value):
    # Structural equality alone treats 1, 1.0 and True as interchangeable.
    return json.dumps(value, sort_keys=True, allow_nan=False, separators=(",", ":"))


def _check_divergence(first, long, t):
    a, b = first["prefix"], long["prefix"]
    if type(t) is not int or not 0 < t < min(len(a), len(b)):
        raise ValueError("invalid divergence tick")
    slots = [point.get("birth", {}).get("selected") for point in (a[t], b[t])]
    if not all(isinstance(s, str) and s for s in slots) or slots[0] == slots[1]:
        raise ValueError("expected different selections at the recorded birth")


def _same_path(first, long, divergence_tick):
    """Compare live dynamics up to the first different admission, if any."""
    if (len(first["forecasts"]) != 1 or not long["forecasts"]
            or first["forecasts"][0]["tick"] != 0
            or _canonical(first["forecasts"][0]) != _canonical(long["forecasts"][0])):
        raise ValueError("different initial forecasts")
    a, b = first["prefix"], long["prefix"]
    if divergence_tick is None:
        if _canonical(a) != _canonical(b) or _canonical(first["tails"]) != _canonical(long["tails"]):
            raise ValueError("different live paths despite identical decisions")
        return True
    t = divergence_tick
    _check_divergence(first, long, t)
    # The step ending at t precedes the new selection. The post-birth state
    # and all subsequent admissions are free to differ.
    if (_canonical(a[:t]) != _canonical(b[:t])
            or _canonical(a[t]["propagations"]) != _canonical(b[t]["propagations"])):
        raise ValueError("live paths diverge before the recorded birth")
    return False


def _step_gap(steps, archived, frame):
    """Compare complete physical spinors in a common frame after each midpoint solve."""
    keys = ("schema", "dt", "settings", "bridge_fingerprint", "hamiltonian_fingerprint",
            "active_parameter_indices", "active_shape_mask", "midpoint_metric_rank",
            "require_full_rank")
    largest = 0.
    differences = 0
    for x, y in zip(steps, archived, strict=True):
        # Rounding can change the first iterate below tolerance. Both solves
        # must converge independently under exactly the same settings.
        if (any(x[k] != y[k] for k in keys)
                or not all(_valid_solve(s) and type(s["iterations"]) is int
                           and 1 <= s["iterations"] <= s["settings"]["maximum_iterations"] for s in (x, y))
                or abs(x["iterations"] - y["iterations"]) > 1
                or not abs(x["midpoint_tdse_defect_norm"] - y["midpoint_tdse_defect_norm"]) <= DEFECT_LIMIT):
            raise ValueError("archived midpoint mismatch")
        differences += x["iterations"] != y["iterations"]
        gap = field_gap(x["after"], y["after"], frame)
        if not gap <= FIELD_LIMIT:
            raise ValueError("archived physical spinor mismatch")
        largest = max(largest, gap)
    return largest, differences


def _archived_path(first, long, t, frame):
    """Numerical cross-run comparison after both traces passed their individual audits."""
    if t is not None:
        _check_divergence(first, long, t)
    if (len(first["forecasts"]) != 1 or not long["forecasts"]
            or first["prefix"][0]["after"] != long["prefix"][0]["after"]):
        raise ValueError("different initial inclusions")
    a, b = first["forecasts"][0], long["forecasts"][0]
    if (a["tick"] != 0 or b["tick"] != 0 or a["selected"] != b["selected"]
            or len(a["branches"]) != 2):
        raise ValueError("different initial forecast decisions")
    preview = live = 0.
    differences = 0
    for x, y in zip(a["branches"], b["branches"], strict=True):
        if x["slot"] != y["slot"]:
            raise ValueError("different preview branches")
        gap, count = _step_gap(x["steps"], y["steps"], frame)
        preview = max(preview, gap)
        differences += count

    def path(trace):
        if t is not None:
            return trace["prefix"][:t+1]
        return trace["prefix"] + trace["tails"]["parent"]["path"]

    for i, (x, y) in enumerate(zip(path(first), path(long), strict=True)):
        if i != t and (x["metadata"] != y["metadata"]
                       or x.get("birth", {}).get("selected") != y.get("birth", {}).get("selected")):
            raise ValueError("different archived live admissions")
        if i:
            gap, count = _step_gap(x["propagations"], y["propagations"], frame)
            live = max(live, gap)
            differences += count
    return live, preview, differences


def verify_pairs_v316(report, directory, archive_directory):
    """Check one raw pair at a time, using archived controls only on old launches."""
    if report.get("passed") is not True:
        raise ValueError("failed first-birth campaign")
    pairs = identical = numerical = differences = 0
    max_live = max_preview = 0.
    for case, frame, n in product(CASES, FRAMES, LEVELS):
        cell = report["measurements"][case]["allocation"][f"{frame}-{n}"]
        folder = archive_directory if case in INHERITED else directory
        first = _load(directory, (case, frame, FIRST, n), cell["first_trace"])
        long = _load(folder, (case, frame, LONG_FIRST, n), cell["long_trace"])
        tick = cell["divergence_tick"]
        try:
            identical += _same_path(first, long, tick)
        except ValueError:
            if case not in INHERITED:
                raise
            live, preview, count = _archived_path(first, long, tick, frame)
            differences += count
            numerical += tick is None
            max_live, max_preview = max(live, max_live), max(preview, max_preview)
        pairs += 1
    return dict(pairs=pairs, identical=identical, numerical=numerical,
                divergent=pairs-identical-numerical, max_live_gap=max_live, max_preview_gap=max_preview,
                iteration_differences=differences)


def verify_controls_v316(directory, rows315, rows314, rows313, rows312):
    """Bind all 180 earlier traces to pinned controls and repeat their compact audits."""
    controls = check_archive_v316(rows315, rows314, rows313, rows312)
    for job, row in zip(ARCHIVED, controls, strict=True):
        trace = _load(directory, job, row["trace_fingerprint"])
        if "cutoff" in row:
            compact = compact_margin_v315(trace)
        elif "forecasts" in row:
            compact = compact_horizon_v314(trace)
        else:
            compact = _compact_joint(trace)
        compact["replayed"] = True
        compact["fingerprint"] = stable_hash_v294(compact)
        if row != compact:
            raise ValueError("archived trace differs from pinned control")
    return len(controls)
