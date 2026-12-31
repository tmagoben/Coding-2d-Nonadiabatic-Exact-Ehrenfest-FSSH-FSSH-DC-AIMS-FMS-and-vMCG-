"""Pin the full v0.30.13 campaign before selecting residual-clock controls."""
from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v313_archive import _identity, controls_match_v313
from .v313_joint import JOBS

V313_ROWS_HASH = "3510811b77d9b5b0114e47f74589f84d471fb8fbdbd99a3707252599977c6314"


def check_archive_v314(rows313, rows312):
    """Return the prescribed and instantaneous controls in original job order.

    The two newer launches use the prescribed policy rerun in v0.30.13.
    Only the inherited launches also have direct v0.30.12 receipts.
    """
    for rows in (rows313, rows312):
        if not isinstance(rows, list) or not all(isinstance(row, dict) for row in rows):
            raise ValueError("expected a list of archived SOC rows")
    if tuple(map(_identity, rows313)) != JOBS:
        raise ValueError("incomplete or unordered v0.30.13 archive")
    try:
        if not all(map(_sealed, rows313)) or stable_hash_v294(rows313) != V313_ROWS_HASH:
            raise ValueError("v0.30.13 archive integrity failure")
        # This pins the older archive and compares all 24 repeated controls.
        if not controls_match_v313(rows313, rows312):
            raise ValueError("v0.30.13 controls differ from v0.30.12")
    except TypeError as exc:
        raise ValueError("invalid archived SOC data") from exc
    return [row for row in rows313 if row["timing"] in ("original_residual", "joint")]
