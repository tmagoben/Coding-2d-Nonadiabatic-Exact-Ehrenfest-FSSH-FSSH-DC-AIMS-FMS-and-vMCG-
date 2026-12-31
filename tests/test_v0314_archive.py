"""The lookahead comparison must use the published control trajectories."""
import json
from pathlib import Path

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v313_joint import JOBS
from gaussian_dynamics.v314_archive import V313_ROWS_HASH, check_archive_v314


@pytest.fixture(scope="module")
def archives():
    root = Path(__file__).resolve().parents[1] / "results"
    return tuple(json.loads((root / name).read_text())["rows"] for name in (
        "v0313_joint_evidence.json", "v0312_residual_clock_evidence.json"))


def test_control_order_and_coverage(archives):
    rows, prior = archives
    controls = check_archive_v314(rows, prior)
    expected = [i for i, job in enumerate(JOBS) if job[2] in ("original_residual", "joint")]
    assert len(controls) == len(expected) == 48
    assert all(row is rows[i] for row, i in zip(controls, expected, strict=True))
    assert stable_hash_v294(rows) == V313_ROWS_HASH


def test_full_archives_required_before_filtering(archives):
    rows, prior = archives
    for changed in (rows[::-1], rows[:-1], [rows[1], *rows[1:]]):
        with pytest.raises(ValueError, match="unordered"):
            check_archive_v314(changed, prior)
    with pytest.raises(ValueError, match="v0.30.12"):
        check_archive_v314(rows, prior[:-1])
    # Even a resealed change to a discarded fixed-time trajectory must fail.
    assert rows[0]["timing"] == "original_uniform"
    altered = dict(rows[0], replayed=False)
    with pytest.raises(ValueError, match="integrity"):
        check_archive_v314([altered, *rows[1:]], prior)
    altered.pop("fingerprint")
    altered["fingerprint"] = stable_hash_v294(altered)
    with pytest.raises(ValueError, match="integrity"):
        check_archive_v314([altered, *rows[1:]], prior)
