"""Pin the four published comparison policies before testing selective forecasting."""
from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v313_archive import _identity
from .v314_archive import check_archive_v314
from .v314_horizon import JOBS

V314_ROWS_HASH = "2c7774386021d3b72bdaf5bcb6684ff63fed150125b75fc90960b5487307d7d2"


def check_archive_v315(rows314, rows313, rows312):
    """Return v0.30.13 residual controls followed by both v0.30.14 forecast arms.

    Preserve the original job order within each block. Recompute comparison
    scores from these verified rows independently of the archived measurements.
    """
    if not isinstance(rows314, list) or not all(isinstance(row, dict) for row in rows314):
        raise ValueError("expected a list of archived SOC rows")
    if tuple(map(_identity, rows314)) != JOBS:
        raise ValueError("incomplete or unordered v0.30.14 archive")
    try:
        if (not all(row.get("replayed") is True and _sealed(row) for row in rows314)
                or stable_hash_v294(rows314) != V314_ROWS_HASH):
            raise ValueError("v0.30.14 archive integrity failure")
    except TypeError as exc:
        raise ValueError("invalid archived SOC data") from exc
    return check_archive_v314(rows313, rows312) + rows314
