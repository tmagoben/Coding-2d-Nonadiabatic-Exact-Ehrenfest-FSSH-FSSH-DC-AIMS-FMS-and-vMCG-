"""Check archive provenance separately from the new displacement ranking."""
from copy import deepcopy
import json
from pathlib import Path

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v313_archive import check_archive_v313, controls_match_v313


@pytest.fixture(scope="module")
def archive():
    path = Path(__file__).resolve().parents[1] / "results/v0312_residual_clock_evidence.json"
    return json.loads(path.read_text())["rows"]


def _reseal(row):
    row.pop("fingerprint")
    row["fingerprint"] = stable_hash_v294(row)


def test_archive_rejects_reordering_and_resealed_changes(archive):
    with pytest.raises(ValueError, match="unordered"):
        check_archive_v313(archive[::-1])
    changed = deepcopy(archive)
    changed[0]["increments"][0] += 1e-12
    with pytest.raises(ValueError, match="integrity"):
        check_archive_v313(changed)
    _reseal(changed[0])
    with pytest.raises(ValueError, match="integrity"):
        check_archive_v313(changed)


def test_controls_match_all_repeated_trajectories(archive):
    rows = [deepcopy(r) for r in archive if r["timing"] in ("original_residual", "original_uniform")]
    assert len(rows) == 24
    for row in rows:
        row.update(trace_fingerprint="a"*64, attempts=[])
        _reseal(row)
    extra = [dict(rows[0], case="new"), dict(rows[0], timing="joint")]
    assert controls_match_v313([*extra, *rows], archive)
    assert not controls_match_v313(rows[:-1], archive)
    assert not controls_match_v313([*rows, rows[-1]], archive)
    rows[-1]["arms"]["parent"]["state"]["coefficients_imag"][0][0] += 1e-12
    _reseal(rows[-1])
    assert not controls_match_v313(rows, archive)
