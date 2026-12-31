"""Check all inherited paths, including selective decisions that skipped forecasts."""
from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v308_spatial import FRAMES
from gaussian_dynamics.v309_benchmark import LEVELS
from gaussian_dynamics.v313_archive import _identity
from gaussian_dynamics.v315_margin import ARMS, CASES, JOBS, SELECTIVE
from gaussian_dynamics.v316_archive import ARCHIVED, V315_ROWS_HASH, check_archive_v316


@pytest.fixture(scope="module")
def archives():
    root = Path(__file__).resolve().parents[1] / "results"
    return tuple(json.loads((root / f"{name}_evidence.json").read_text())["rows"] for name in (
        "v0315_margin", "v0314_horizon", "v0313_joint", "v0312_residual_clock"))


def test_complete_inherited_grid_in_original_blocks(archives):
    latest, forecast, joint, _ = archives
    controls = check_archive_v316(*archives)
    expected = latest + [r for r in joint if r["timing"] in ("original_residual", "joint")] + forecast
    assert tuple(map(_identity, controls)) == ARCHIVED
    assert len(ARCHIVED) == len(set(ARCHIVED)) == 180
    assert set(ARCHIVED) == set(product(CASES, FRAMES, ARMS, LEVELS))
    assert all(x is y for x, y in zip(controls, expected, strict=True))
    assert stable_hash_v294(latest) == V315_ROWS_HASH


def test_reject_missing_duplicate_or_unordered_controls(archives):
    rows, *prior = archives
    for bad in (rows[:-1], [rows[1], *rows[1:]], rows[::-1]):
        with pytest.raises(ValueError, match="unordered v0.30.15"):
            check_archive_v316(bad, *prior)
    with pytest.raises(ValueError, match="unordered v0.30.14"):
        check_archive_v316(rows, prior[0][:-1], *prior[1:])


def test_skipped_forecasts_and_replay_status_are_pinned(archives):
    rows, *prior = archives
    changed = rows.copy()
    index = JOBS.index(("fast", "fixed", SELECTIVE, 5))
    row = changed[index] = deepcopy(rows[index])
    assert row["forecasts"] == []
    row["replayed"] = 1
    with pytest.raises(ValueError, match="integrity"):
        check_archive_v316(changed, *prior)
    row["replayed"] = True
    del row["forecasts"]
    for reseal in (False, True):
        if reseal:
            row.pop("fingerprint")
            row["fingerprint"] = stable_hash_v294(row)
        with pytest.raises(ValueError, match="integrity"):
            check_archive_v316(changed, *prior)
