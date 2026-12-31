"""Controls must include every previously replayed forecast, including both finalists."""
from copy import deepcopy
import json
from pathlib import Path

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v315_archive import V314_ROWS_HASH, check_archive_v315


@pytest.fixture(scope="module")
def archives():
    root = Path(__file__).resolve().parents[1] / "results"
    return tuple(json.loads((root / name).read_text())["rows"] for name in (
        "v0314_horizon_evidence.json", "v0313_joint_evidence.json", "v0312_residual_clock_evidence.json"))


def test_four_policies_preserve_both_blocks(archives):
    forecast, prior, original = archives
    controls = check_archive_v315(forecast, prior, original)
    expected = [r for r in prior if r["timing"] in ("original_residual", "joint")] + forecast
    assert len(controls) == 96 and stable_hash_v294(forecast) == V314_ROWS_HASH
    assert all(x is y for x, y in zip(controls, expected, strict=True))
    assert {r["timing"] for r in controls} == {"original_residual", "joint", "horizon", "long_first"}


def test_all_three_archives_required(archives):
    forecast, prior, original = archives
    for changed in (forecast[:-1], forecast[::-1], [forecast[1], *forecast[1:]]):
        with pytest.raises(ValueError, match="unordered"):
            check_archive_v315(changed, prior, original)
    with pytest.raises(ValueError, match="v0.30.13"):
        check_archive_v315(forecast, prior[:-1], original)
    with pytest.raises(ValueError, match="v0.30.12"):
        check_archive_v315(forecast, prior, original[:-1])


def test_even_resealed_losing_preview_is_pinned(archives):
    forecast, prior, original = archives
    changed = deepcopy(forecast[0])
    first = changed["forecasts"][0]
    loser, = (b for b in first["branches"] if b["slot"] != first["selected"])
    loser["action"] += 1e-12
    for reseal in (False, True):
        if reseal:
            changed.pop("fingerprint")
            changed["fingerprint"] = stable_hash_v294(changed)
        with pytest.raises(ValueError, match="integrity"):
            check_archive_v315([changed, *forecast[1:]], prior, original)
    with pytest.raises(ValueError, match="integrity"):
        check_archive_v315([dict(forecast[0], replayed=1), *forecast[1:]], prior, original)
