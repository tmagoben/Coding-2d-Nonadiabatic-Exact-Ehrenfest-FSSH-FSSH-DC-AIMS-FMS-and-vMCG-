"""Verify the v0.30.12 archive and the controls repeated by v0.30.13."""
from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v312_clock import JOBS, ORIGINAL_JOBS

V312_ROWS_HASH = "2867eaacdcd8b5eb19ae5ce3d2d90997e81481c3a88f173d2352eaec147b4217"


def _identity(row):
    return tuple(row.get(k) for k in ("case", "frame", "timing", "substeps"))


def check_archive_v313(archived_rows):
    """Pin the ordered source rows independently of derived scores and runtime."""
    if tuple(map(_identity, archived_rows)) != JOBS + ORIGINAL_JOBS:
        raise ValueError("incomplete or unordered v0.30.12 archive")
    if not all(map(_sealed, archived_rows)) or stable_hash_v294(archived_rows) != V312_ROWS_HASH:
        raise ValueError("v0.30.12 archive integrity failure")


def controls_match_v313(rows, archived_rows):
    """Compare all 24 repeated controls, excluding version-specific receipt hashes.

    The campaign audit checks fresh seals and coverage, including the new cases.
    Compare only the original cases here and reject missing or duplicate controls.
    """
    check_archive_v313(archived_rows)
    controls = {_identity(r): r for r in archived_rows
                if r["timing"] in ("original_residual", "original_uniform")}
    seen = set()
    for row in rows:
        key = _identity(row)
        if key not in controls:
            continue
        if key in seen:
            return False
        seen.add(key)
        old = controls[key]
        fields = old.keys() - {"fingerprint", "trace_fingerprint"}
        if not fields <= row.keys():
            return False
        # Canonical comparison also distinguishes true from 1 and 0.0 from -0.0.
        if stable_hash_v294({k: row[k] for k in fields}) != stable_hash_v294({k: old[k] for k in fields}):
            return False
    return seen == controls.keys()
