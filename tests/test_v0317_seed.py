"""Policy tests independent of reported accuracy and retained trajectories."""
import json

import pytest

from gaussian_dynamics import v315_margin
from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v317_receipts import compact_seed_v317
from gaussian_dynamics.v317_seed import (CASES, FIRST, HOLDOUTS, LOCK, SEED, SETTINGS, SHAPES,
                                         replay_seed_v317, seed_run_v317)


def test_pair_design_changes_one_initial_parameter():
    for side in ("left", "right"):
        baseline = (*CASES[side], *SHAPES[side])
        for name, i in (("width", 2), ("chirp", 3), ("speed", 1)):
            key = f"{name}_{side}"
            new = (*HOLDOUTS[key], *SHAPES[key])
            assert [j for j, pair in enumerate(zip(new, baseline)) if pair[0] != pair[1]] == [i]


def test_width_solver_is_tighter_for_the_whole_pair():
    for side in ("left", "right"):
        width = SETTINGS[f"width_{side}"]
        reference = SETTINGS[f"speed_{side}"]
        assert reference == SETTINGS[f"chirp_{side}"]
        assert width.absolute_tolerance == 1e-13 < reference.absolute_tolerance
        assert width.relative_tolerance == 1e-12 < reference.relative_tolerance
        assert width.tangent_step == reference.tangent_step
        assert width.maximum_iterations == reference.maximum_iterations


@pytest.mark.parametrize("job", [
    ("central", "fixed", FIRST, 5), ("left", "fixed", SEED, 5.),
    ("speed_left", "unknown", SEED, 10), ("other", "moving", SEED, 20),
])
def test_reject_wrong_job(job):
    with pytest.raises(ValueError, match="unsupported"):
        seed_run_v317(*job)


def test_lock_is_a_constraint_and_failure_cannot_fall_back(monkeypatch):
    def reject(state, bridge, mask, used, *, required_slot):
        assert state.time_au == 0 and required_slot == LOCK
        return state, dict(selected=None, trials=[])
    monkeypatch.setattr(v315_margin, "_grow", reject)
    with pytest.raises(ValueError, match="initial birth rejected"):
        seed_run_v317("width_left", "fixed", SEED, 5)


def test_serialized_replay_never_calls_a_preview(monkeypatch):
    requests = []
    grow = v315_margin._grow

    def observe(state, bridge, mask, used, **kwargs):
        requests.append(kwargs["required_slot"])
        return grow(state, bridge, mask, used, **kwargs)

    monkeypatch.setattr(v315_margin, "_grow", observe)
    monkeypatch.setattr(v315_margin, "_preview", lambda *a: pytest.fail("unexpected forecast"))
    trace = seed_run_v317("chirp_left", "fixed", SEED, 5)
    assert requests == [LOCK] + [None]*5
    assert trace["forecasts"] == []
    raw = json.loads(json.dumps(trace, allow_nan=False))
    row = compact_seed_v317(raw)
    assert row["shape"] == [1.1, -.25] and row["births"][0]["winner"]["slot"] == LOCK
    assert row["activation"]["trial_metric_rank"] is None
    assert replay_seed_v317(raw) == trace
    assert requests == ([LOCK] + [None]*5)*2
    raw["prefix"][0]["after"]["q"][0][0] += .01
    raw.pop("fingerprint")
    raw["fingerprint"] = stable_hash_v294(raw)
    with pytest.raises(ValueError, match="initial Gaussian"):
        compact_seed_v317(raw)
