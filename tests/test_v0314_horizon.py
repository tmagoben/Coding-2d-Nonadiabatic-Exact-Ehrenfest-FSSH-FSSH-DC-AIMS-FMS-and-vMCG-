"""Selection, time accounting and replay of both finalists on the SOC grid."""
from copy import deepcopy
import json
import math

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v314_horizon import (ACTION_TIE, LONG_FIRST, POLICY, choose_v314, duration_ticks_v314,
                                             horizon_run_v314, replay_horizon_v314, shortlist_v314, targets_v314)
from gaussian_dynamics.v314_receipts import action_v314, compact_horizon_v314, horizon_history_v314


def test_eligibility_canonical_ties_and_top_two():
    trials = [dict(reason="metric_rejected", slot="unusable"),
              dict(reason="not_selected", slot="low", predicted_gain=0.01),
              dict(reason="admitted", slot="first", predicted_gain=0.2),
              dict(reason="not_selected", slot="second", predicted_gain=0.2+5e-15)]
    assert shortlist_v314(trials) == ["first", "second"]
    assert shortlist_v314(trials[:1]) == []
    assert shortlist_v314(trials[:2]) == ["low"]
    a, b = dict(slot="first", action=1e-8), dict(slot="second", action=1e-8-ACTION_TIE/2)
    assert choose_v314([a, b]) == "first"
    b["action"] -= 2*ACTION_TIE
    assert choose_v314([a, b]) == "second" and choose_v314([a, b], 30) == "first"


@pytest.mark.parametrize("bad", [math.inf, -1e-9, math.nan])
def test_invalid_losing_branch_is_fatal(bad):
    with pytest.raises(ValueError):
        choose_v314([dict(slot="best", action=0.), dict(slot="other", action=bad)])
    with pytest.raises(ValueError):
        action_v314(0, 5, [1., 2., 3., 4., bad])


def test_clock_does_not_integrate_the_unsquared_norm_in_the_preview():
    assert duration_ticks_v314(POLICY, 0) == duration_ticks_v314(LONG_FIRST, 1) == 5
    assert duration_ticks_v314(LONG_FIRST, 0) == 30
    for n in (5, 10, 20):
        assert len(targets_v314(34, n)) == n and targets_v314(34, n)[-1] == .039
        assert action_v314(34, n, [2.]*n) == pytest.approx(.020)
        assert action_v314(0, n, [2.]*(6*n), 30) == pytest.approx(.120)
    assert action_v314(0, 5, [1., 2., 3., 4., 5.]) == pytest.approx(.055)
    with pytest.raises(ValueError):
        action_v314(0, 5, [1.]*4)


@pytest.mark.parametrize("args", [("invalid", "moving", POLICY, 5), ("central", "bad", POLICY, 10),
                                  ("central", "fixed", "joint", 10), ("central", "fixed", POLICY, 5.),
                                  ("reverse", "fixed", LONG_FIRST, 1)])
def test_identity(args):
    with pytest.raises(ValueError):
        horizon_run_v314(*args)


def test_live_reverse_branch_commit_and_replay():
    trace = horizon_run_v314("reverse", "fixed", LONG_FIRST, 5)
    stored = json.loads(json.dumps(trace, allow_nan=False))
    assert trace == replay_horizon_v314(stored)
    row = compact_horizon_v314(stored)
    assert horizon_history_v314(row) is not None
    first = trace["forecasts"][0]
    minus, plus = first["branches"]
    assert (minus["slot"], plus["slot"]) == ("momentum:-1", "momentum:+1")
    assert first["selected"] == plus["slot"] and plus["action"] < minus["action"]
    assert len(minus["steps"]) == len(plus["steps"]) == 30
    # Each shadow was propagated to 0.030, while the live clock is still at zero.
    start = trace["prefix"][0]["after"]
    assert start == plus["steps"][0]["before"] and start["time_au"] == 0.
    assert start["coefficients_real"][1] == start["coefficients_imag"][1] == [0.]*4
    assert trace["prefix"][1]["propagations"] == plus["steps"][:1]
    assert trace["prefix"][1]["clock"]["increment"] == row["increments"][0]
    assert row["diagnostics"]["microsteps"] == 80
    assert sum(len(b["steps"]) for f in trace["forecasts"] for b in f["branches"]) == 110

    tampered = deepcopy(stored)
    tampered["forecasts"][0]["branches"][0]["action"] *= 1.01
    with pytest.raises(ValueError, match="fingerprint"):
        replay_horizon_v314(tampered)
    tampered.pop("fingerprint")
    tampered["fingerprint"] = stable_hash_v294(tampered)
    with pytest.raises(ValueError, match="history"):
        compact_horizon_v314(tampered)
    with pytest.raises(ValueError, match="replay"):
        replay_horizon_v314(tampered)
