"""Verify the five inherited policies before running first-birth forecasts."""
from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v313_archive import _identity
from .v315_archive import check_archive_v315
from .v315_benchmark import ARCHIVED as PRIOR_JOBS
from .v315_margin import JOBS

V315_ROWS_HASH = "4377e1b2b6496a7f4e83422b199ea5920c482676b89acb642c29a364aa970333"
ARCHIVED = JOBS + PRIOR_JOBS


def check_archive_v316(rows315, rows314, rows313, rows312):
    """Keep the 84 v0.30.15 paths first, followed by their 96 earlier controls."""
    if not isinstance(rows315, list) or not all(isinstance(r, dict) for r in rows315):
        raise ValueError("expected a list of archived SOC rows")
    if tuple(map(_identity, rows315)) != JOBS:
        raise ValueError("incomplete or unordered v0.30.15 archive")
    try:
        if (not all(r.get("replayed") is True and _sealed(r) for r in rows315)
                or stable_hash_v294(rows315) != V315_ROWS_HASH):
            raise ValueError("v0.30.15 archive integrity failure")
    except TypeError as exc:
        raise ValueError("invalid archived SOC data") from exc
    return rows315 + check_archive_v315(rows314, rows313, rows312)
