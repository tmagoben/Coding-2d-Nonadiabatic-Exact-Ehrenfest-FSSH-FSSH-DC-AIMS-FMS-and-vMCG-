"""Authenticate the complete earlier campaigns before selecting matched controls."""
from itertools import product

from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v313_archive import _identity
from .v316_archive import check_archive_v316
from .v316_first import JOBS
from .v317_seed import BASES, INHERITED

V316_ROWS_HASH = "ec9f8b040882fb8aae1684e9e60ac09f310a8256a99baeea7f246b2d8c75d4d1"
ARCHIVED = tuple(product(INHERITED, FRAMES, BASES, LEVELS))


def check_archive_v317(rows316, rows315, rows314, rows313, rows312):
    """Use the original first-only, greedy and prescribed rows for each old launch."""
    if not isinstance(rows316, list) or not all(isinstance(r, dict) for r in rows316):
        raise ValueError("expected a list of archived SOC rows")
    if tuple(map(_identity, rows316)) != JOBS:
        raise ValueError("incomplete or unordered v0.30.16 archive")
    try:
        if (not all(r.get("replayed") is True and _sealed(r) for r in rows316)
                or stable_hash_v294(rows316) != V316_ROWS_HASH):
            raise ValueError("v0.30.16 archive integrity failure")
    except TypeError as exc:
        raise ValueError("invalid archived SOC data") from exc
    prior = check_archive_v316(rows315, rows314, rows313, rows312)
    controls = {_identity(r): r for r in rows316 + prior if r["timing"] in BASES}
    return [controls[job] for job in ARCHIVED]
