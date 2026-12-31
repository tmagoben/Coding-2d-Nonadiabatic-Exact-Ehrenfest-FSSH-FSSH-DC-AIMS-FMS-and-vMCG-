"""Check archived margin counts independently of physical endpoints."""
import json
from pathlib import Path

import pytest

from gaussian_dynamics.v314_horizon import LONG_FIRST, POLICY
from gaussian_dynamics.v315_calibration import calibration_v315
from gaussian_dynamics.v315_margin import CUTOFF


@pytest.fixture(scope="module")
def rows():
    path = Path(__file__).resolve().parents[1] / "results/v0314_horizon_evidence.json"
    return json.loads(path.read_text())["rows"]


def test_calibration_ranges_without_endpoints(rows):
    keys = ("case", "frame", "timing", "substeps", "attempts")
    minimal = [{k: row[k] for k in keys} for row in rows]
    data = calibration_v315(minimal)
    assert data == calibration_v315(rows)
    assert data["searches"] == 288 and data["cutoff"] == CUTOFF == .00125
    for key, count, lo, hi in (
        ("first", 48, .0005824296052099016, .0018221926468899253),
        ("later", 240, .0015154910482843248, .2781139730242533),
        ("overturned_first", 6, .0010643315578198192, .0010643315578294714),
    ):
        assert data[key] == pytest.approx(dict(count=count, min=lo, max=hi), rel=0, abs=1e-15)


def test_sweep_counts_historical_searches_by_policy(rows):
    sweep = calibration_v315(rows)["sweep"]
    assert [s["cutoff"] for s in sweep] == [.001, CUTOFF, .0015]
    for sample, per_policy, caught in zip(sweep, (6, 18, 18), (0, 6, 6)):
        assert sample["screened"] == 2*per_policy
        assert (sample["caught"], sample["missed"]) == (caught, 6-caught)
        assert sample["by_policy"] == {
            POLICY: dict(searches=144, screened=per_policy, caught=0, missed=0),
            LONG_FIRST: dict(searches=144, screened=per_policy, caught=caught, missed=6-caught),
        }


def test_unordered_history_rejected(rows):
    with pytest.raises(ValueError, match="unordered"):
        calibration_v315(rows[::-1])
