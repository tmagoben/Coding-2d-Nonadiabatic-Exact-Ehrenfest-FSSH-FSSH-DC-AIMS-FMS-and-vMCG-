"""Offline audit of seeded, forecast and archived SOC trajectories."""
from itertools import product

from .pre_ml_contract_v294 import stable_hash_v294
from .v313_candidates import validate_trials_v313
from .v313_joint import TRACE_SCHEMA as JOINT_SCHEMA, _compact_joint
from .v315_margin import TRACE_SCHEMA as MARGIN_SCHEMA
from .v315_receipts import compact_margin_v315
from .v316_benchmark import _before_choice
from .v316_first import TRACE_SCHEMA as FIRST_SCHEMA
from .v316_precision import trials_match
from .v316_receipts import compact_first_v316
from .v316_traces import _canonical, _load, _step_gap
from .v317_archive import ARCHIVED, check_archive_v317
from .v317_receipts import compact_seed_v317
from .v317_seed import CASES, DEFAULT, FIRST, FRAMES, INHERITED, JOBS, LEVELS, LOCK, SEED, TRACE_SCHEMA


def _verify(directory, jobs, rows, compactors):
    for job, row in zip(jobs, rows, strict=True):
        trace = _load(directory, job, row["trace_fingerprint"])
        compact = compactors.get(trace.get("schema"))
        if compact is None:
            raise ValueError("unexpected raw trace schema")
        rebuilt = dict(compact(trace), replayed=True)
        rebuilt["fingerprint"] = stable_hash_v294(rebuilt)
        if _canonical(rebuilt) != _canonical(row):
            raise ValueError("raw trace differs from compact row")
    return len(jobs)


def verify_traces_v317(report, directory):
    """Reconstruct every fresh compact receipt, including the full initial shape."""
    if report.get("passed") is not True:
        raise ValueError("failed seed campaign")
    return _verify(directory, JOBS, report["rows"], {TRACE_SCHEMA: compact_seed_v317})


def verify_controls_v317(directory, rows316, rows315, rows314, rows313, rows312):
    """Use each control's own schema after verifying all ancestor row hashes."""
    rows = check_archive_v317(rows316, rows315, rows314, rows313, rows312)
    return _verify(directory, ARCHIVED, rows, {FIRST_SCHEMA: compact_first_v316,
                                               MARGIN_SCHEMA: compact_margin_v315,
                                               JOINT_SCHEMA: _compact_joint})


def _parent(state):
    # The initial checkpoint is recorded *after* insertion. Only the empty
    # child's location and momentum can depend on the first choice.
    return _canonical(dict(state, q=state["q"][:1], p=state["p"][:1]))


def _same_first(seed, first, archived):
    a, b = seed["prefix"][0], first["prefix"][0]
    x, y = a["birth"], b["birth"]
    if (seed["forecasts"] != [] or len(first["forecasts"]) != 1
            or first["forecasts"][0]["tick"] != 0 or first["forecasts"][0]["selected"] != y["selected"]
            or x["selected"] != LOCK or y["selected"] is None):
        raise ValueError("inconsistent forecast allocation or initial choice")
    if (any(seed[k] != first[k] for k in ("operator", "initial", "epsilon"))
            or seed["shape"] != first.get("shape", list(DEFAULT))
            or a["metadata"] != b["metadata"] or _parent(a["after"]) != _parent(b["after"])):
        raise ValueError("different initial parent or model")
    u, v = _before_choice(x), _before_choice(y)
    if (not all(validate_trials_v313(s, set(), s["selected"]) for s in (x, y))
            or not (trials_match(u, v) if archived else _canonical(u) == _canonical(v))):
        raise ValueError("different initial searches")
    return x["selected"] == y["selected"]


def _archived_live(seed, first, frame):
    """Compare every common solve after the independent raw receipt checks."""
    tail = seed["tails"]["parent"]
    other = first["tails"]["parent"]
    if (seed["prefix"][0]["after"] != first["prefix"][0]["after"]
            or tail["initial_mask"] != other["initial_mask"]):
        raise ValueError("different initial inclusion or fork mask")
    largest, count = 0., 0
    for paths in ((seed["prefix"][1:], first["prefix"][1:]), (tail["path"], other["path"])):
        for a, b in zip(*paths, strict=True):
            if a["metadata"] != b["metadata"]:
                raise ValueError("different packet histories")
            for key in ("birth", "veto"):
                x, y = a.get(key), b.get(key)
                if x is None and y is None:
                    continue
                if (not x or not y or x["selected"] != y["selected"]
                        or not trials_match(x["trials"], y["trials"])):
                    raise ValueError("different live admissions")
            gap, differences = _step_gap(a["propagations"], b["propagations"], frame)
            largest = max(largest, gap)
            count += differences
    return largest, count


def verify_pairs_v317(report, directory, archive_directory):
    """Different first choices allow different futures. Equal choices imply a common path."""
    if report.get("passed") is not True:
        raise ValueError("failed seed campaign")
    identical = numerical = divergent = differences = 0
    largest = 0.
    for case, frame, n in product(CASES, FRAMES, LEVELS):
        cell = report["measurements"][case]["comparison"][f"{frame}-{n}"]
        archived = case in INHERITED
        seed = _load(directory, (case, frame, SEED, n), cell["seed_trace"])
        first = _load(archive_directory if archived else directory,
                      (case, frame, FIRST, n), cell["first_trace"])
        same = _same_first(seed, first, archived)
        if cell["same_first"] is not same:
            raise ValueError("reported first-choice agreement disagrees with raw selections")
        if not same:
            divergent += 1
        elif all(_canonical(seed[k]) == _canonical(first[k]) for k in ("prefix", "tails")):
            identical += 1
        elif archived:
            gap, count = _archived_live(seed, first, frame)
            largest = max(largest, gap)
            differences += count
            numerical += 1
        else:
            raise ValueError("different live paths despite identical first choices")
    return dict(pairs=identical+numerical+divergent, identical=identical, numerical=numerical,
                divergent=divergent, max_live_gap=largest, iteration_differences=differences)


def verify_cross_v317(report, directory):
    """The two off-diagonal timing controls have their own schema and schedules."""
    from .v317_cross import CROSS_JOBS, SCHEMA, compact_cross_v317

    if report.get("passed") is not True:
        raise ValueError("failed seed campaign")
    return _verify(directory, CROSS_JOBS, report["cross_rows"], {SCHEMA: compact_cross_v317})
