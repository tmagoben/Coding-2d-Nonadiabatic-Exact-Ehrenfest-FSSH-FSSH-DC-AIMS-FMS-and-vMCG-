"""Fully paired control coverage, selection and provenance."""
from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v308_reference import CASES
from gaussian_dynamics.v308_spatial import FRAMES
from gaussian_dynamics.v309_benchmark import LEVELS
from gaussian_dynamics.v311_births import PLANS
from gaussian_dynamics.v312_controls import control_scores_v312


@pytest.fixture(scope="module")
def archives():
    root = Path(__file__).resolve().parents[1] / "results"
    return [json.loads((root / name).read_text()) for name in
            ("v0309_moving_soc_evidence.json", "v0311_birth_order_evidence.json")]


def test_rescored_controls_use_unpruned_eight_and_both_seven_packet_arms(archives):
    old, matched = archives
    scores = control_scores_v312(old["rows"], matched["rows"])
    assert set(scores) == set(product(CASES, FRAMES, LEVELS))
    for (case, frame, n), cells in scores.items():
        mesh = f"{frame}-{n}"
        assert set(cells) == {"eight", *PLANS}
        assert set(cells["eight"]) == {"parent"}
        expected = old["measurements"][case]["early"]["endpoints"][mesh]["keep"]
        assert cells["eight"]["parent"] == pytest.approx(expected, abs=1e-11, rel=0)
        for name in PLANS:
            assert set(cells[name]) == {"parent", "child"}
            for arm, result in cells[name].items():
                assert set(result) == {"grid_error", "sine_error", "triplet_error", "norm_squared"}
                expected = matched["measurements"][case]["endpoints"][mesh][name][arm]
                assert result == pytest.approx({k: expected[k] for k in result}, abs=1e-11, rel=0)


def test_missing_or_resealed_control_is_rejected(archives):
    old, matched = (a["rows"] for a in archives)
    with pytest.raises(ValueError, match="v0.30.9"):
        control_scores_v312(old[:-1], matched)
    changed = deepcopy(matched)
    changed[0]["arms"]["child"]["state"]["coefficients_real"][0][0] += .001
    del changed[0]["fingerprint"]
    changed[0]["fingerprint"] = stable_hash_v294(changed[0])
    with pytest.raises(ValueError, match="v0.30.11"):
        control_scores_v312(old, changed)


def test_invalid_comparator_stops_before_simulation(monkeypatch, archives):
    from gaussian_dynamics import v312_benchmark

    def forbid(**kwargs):
        pytest.fail("started campaign with mismatched prior evidence")

    monkeypatch.setattr(v312_benchmark, "clock_rows_v312", forbid)
    with pytest.raises(ValueError, match="v0.30.11"):
        v312_benchmark.run_v312_campaign(archives[0]["rows"], archives[1]["rows"][1:])
