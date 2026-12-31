"""The entire v0.30.16 campaign is pinned before filtering to three controls."""
from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v308_spatial import FRAMES
from gaussian_dynamics.v309_benchmark import LEVELS
from gaussian_dynamics.v313_archive import _identity
from gaussian_dynamics.v317_archive import ARCHIVED, V316_ROWS_HASH, check_archive_v317
from gaussian_dynamics.v317_receipts import seed_history_v317
from gaussian_dynamics.v317_seed import BASES, INHERITED, JOBS


@pytest.fixture(scope="module")
def archives():
    root = Path(__file__).resolve().parents[1] / "results"
    return tuple(json.loads((root / f"{name}_evidence.json").read_text())["rows"] for name in (
        "v0316_first", "v0315_margin", "v0314_horizon", "v0313_joint", "v0312_residual_clock"))


def test_unique_verified_controls_and_complete_old_histories(archives):
    controls = check_archive_v317(*archives)
    assert stable_hash_v294(archives[0]) == V316_ROWS_HASH
    assert tuple(map(_identity, controls)) == ARCHIVED == tuple(product(INHERITED, FRAMES, BASES, LEVELS))
    assert len(set(ARCHIVED)) == len(controls) == 144
    assert set(JOBS).isdisjoint(ARCHIVED)
    assert all(seed_history_v317(r) is not None for r in controls)


def test_do_not_drop_a_broken_control_archive(archives):
    latest, previous, *prior = archives
    for rows in (latest[::-1], latest[:-1], [latest[1]]+latest[1:]):
        with pytest.raises(ValueError, match="unordered v0.30.16"):
            check_archive_v317(rows, previous, *prior)
    with pytest.raises(ValueError, match="unordered v0.30.15"):
        check_archive_v317(latest, previous[:-1], *prior)


@pytest.mark.parametrize("policy", ["first_only", "selective"])
def test_resealed_changes_to_used_and_unused_rows_are_detected(archives, policy):
    latest, *prior = archives
    rows = latest.copy()
    index = next(i for i, r in enumerate(rows) if r["timing"] == policy)
    row = rows[index] = deepcopy(rows[index])
    row["diagnostics"]["microsteps"] += 1
    row.pop("fingerprint")
    row["fingerprint"] = stable_hash_v294(row)
    with pytest.raises(ValueError, match="integrity"):
        check_archive_v317(rows, *prior)
