"""First-only scheduling, preview isolation and numerical replay."""
import json

import pytest

from gaussian_dynamics import v315_margin
from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v312_clock import TIMES
from gaussian_dynamics.v313_candidates import validate_trials_v313
from gaussian_dynamics.v314_horizon import choose_v314, shortlist_v314
from gaussian_dynamics.v316_first import FIRST, first_run_v316, replay_first_v316, screen_v316


def _trials(gain):
    return [dict(slot="rejected", reason="metric_rejected", predicted_gain=10.),
            dict(slot="a", reason="not_selected", predicted_gain=1.),
            dict(slot="b", reason="admitted", predicted_gain=gain)]


@pytest.mark.parametrize("policy,expected", [
    (FIRST, [30, 0, 30, 0]),
    ("horizon", [5, 5, 5, 5]),
    ("long_first", [30, 5, 30, 5]),
    ("selective", [0, 0, 30, 30]),
    ("joint", [0, 0, 0, 0]),
    ("original_residual", [0, 0, 0, 0]),
])
def test_wide_gap_and_exact_tie_at_initial_and_later_birth(policy, expected):
    decisions = [screen_v316(policy, tick, _trials(gain)) for gain in (.25, 1.) for tick in (0, 17)]
    assert [d["ticks"] for d in decisions] == expected
    assert all(d["slots"] == ["a", "b"] for d in decisions)
    assert [d["gap"] for d in decisions] == [.75, .75, 0., 0.]


def test_only_first_birth_requires_a_pair():
    one = _trials(.5)[:2]
    with pytest.raises(ValueError, match="two admissible"):
        screen_v316(FIRST, 0, one)
    assert screen_v316(FIRST, 1, one) == dict(tick=1, slots=["a"], gap=None, ticks=0)
    with pytest.raises(ValueError, match="no admissible"):
        screen_v316(FIRST, 1, one[:1])


@pytest.mark.parametrize("policy,tick", [(FIRST, False), (FIRST, -1), (FIRST, len(TIMES)-1), ("invalid", 0)])
def test_invalid_forecast_request(policy, tick):
    with pytest.raises(ValueError, match="invalid forecast"):
        screen_v316(policy, tick, _trials(.5))


@pytest.mark.parametrize("job", [
    ("central", "fixed", "long_first", 5),  # archived control
    ("left", "fixed", FIRST, 5.),
    ("left", "fixed", FIRST, 15),
    ("left", "unknown", FIRST, 5),
    ("unknown", "moving", FIRST, 10),
    ("right", "fixed", "unknown", 20),
])
def test_unsupported_job(job):
    with pytest.raises(ValueError, match="unsupported"):
        first_run_v316(*job)


def test_live_first_birth_and_serialized_replay(monkeypatch):
    calls = []
    preview = v315_margin._preview

    def spy(state, bridge, mask, targets, settings, slot):
        calls.append((state.time_au, slot, tuple(targets)))
        return preview(state, bridge, mask, targets, settings, slot)

    monkeypatch.setattr(v315_margin, "_preview", spy)
    trace = first_run_v316("left", "fixed", FIRST, 5)
    stored = json.loads(json.dumps(trace, allow_nan=False))
    assert stored["cutoff"] is None
    initial = stored["prefix"][0]
    slots = shortlist_v314(initial["birth"]["trials"])
    expected = [(0., slot, TIMES[1:31]) for slot in slots]
    assert len(slots) == 2 and calls == expected
    forecast, = stored["forecasts"]
    branches = forecast["branches"]
    assert forecast["tick"] == 0 and [b["slot"] for b in branches] == slots
    assert all(len(b["steps"]) == 30 for b in branches)
    winner = choose_v314(branches, 30)
    assert initial["birth"]["selected"] == forecast["selected"] == winner
    chosen = next(b for b in branches if b["slot"] == winner)
    start = initial["after"]
    assert start == chosen["steps"][0]["before"] and start["time_au"] == 0.
    assert start["coefficients_real"][1] == start["coefficients_imag"][1] == [0.]*4
    assert stored["prefix"][1]["propagations"] == chosen["steps"][:1]
    used = {winner}
    later = [cp["birth"] for cp in stored["prefix"][1:] if "birth" in cp]
    assert len(later) == 5
    for birth in later:
        assert validate_trials_v313(birth, used)
        used.add(birth["selected"])
    assert len(used) == 6

    calls.clear()
    assert replay_first_v316(stored) == trace
    assert calls == expected
    loser = next(b for b in branches if b["slot"] != winner)
    loser["action"] += 1e-12
    with pytest.raises(ValueError, match="fingerprint"):
        replay_first_v316(stored)
    stored.pop("fingerprint")
    stored["fingerprint"] = stable_hash_v294(stored)
    with pytest.raises(ValueError, match="replay mismatch"):
        replay_first_v316(stored)
