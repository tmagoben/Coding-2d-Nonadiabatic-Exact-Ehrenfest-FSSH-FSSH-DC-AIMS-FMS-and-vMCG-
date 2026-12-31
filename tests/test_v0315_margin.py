"""Selective preview boundaries, live state isolation and full branch replay."""
import json
import math

import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v312_clock import TIMES
from gaussian_dynamics.v314_horizon import LONG_FIRST, POLICY, choose_v314
from gaussian_dynamics.v315_receipts import compact_margin_v315
from gaussian_dynamics.v315_margin import (CUTOFF, GAIN_FLOOR, SELECTIVE, margin_run_v315,
                                             relative_gap_v315, replay_margin_v315, screen_v315)


def _trials(first, second):
    return [dict(slot="veto", reason="residual_rejected", predicted_gain=1000.),
            dict(slot="a", reason="not_selected", predicted_gain=first),
            dict(slot="b", reason="admitted", predicted_gain=second)]


def test_inclusive_cutoff_at_any_birth_and_terminal_clipping():
    # Exact integer subtraction puts the quotient precisely at 1/800.
    close = _trials(800, 799)
    for tick, ticks in ((0, 30), (17, 30), (len(TIMES)-2, 1)):
        assert screen_v315(SELECTIVE, tick, close) == dict(
            tick=tick, slots=["a", "b"], gap=CUTOFF, ticks=ticks)
    far = _trials(800, math.nextafter(799., 0.))
    assert screen_v315(SELECTIVE, 0, far)["ticks"] == 0
    for policy, durations in ((POLICY, [5, 5]), (LONG_FIRST, [30, 5])):
        assert [screen_v315(policy, t, far)["ticks"] for t in (0, 1)] == durations
    for policy in ("joint", "original_residual"):
        assert screen_v315(policy, 0, close)["ticks"] == 0


def test_near_tie_order_floor_and_incomplete_shortlists():
    a, b = .2, .2+5e-15
    decision = screen_v315(SELECTIVE, 3, _trials(a, b))
    assert decision["slots"] == ["a", "b"] and decision["gap"] == (b-a)/b
    assert relative_gap_v315(0, 0) == 0.
    assert relative_gap_v315(GAIN_FLOOR/2, 0) == .5
    one = _trials(1., .9)[:2]
    assert screen_v315(SELECTIVE, 0, one) == dict(tick=0, slots=["a"], gap=None, ticks=0)
    with pytest.raises(ValueError, match="incomplete"):
        screen_v315(LONG_FIRST, 0, one)
    with pytest.raises(ValueError, match="no admissible"):
        screen_v315(SELECTIVE, 0, one[:1])


@pytest.mark.parametrize("bad", [-1e-9, math.inf, math.nan, True])
def test_invalid_gain(bad):
    with pytest.raises(ValueError, match="invalid local gain"):
        relative_gap_v315(.1, bad)


@pytest.mark.parametrize("policy,tick", [("bad", 0), (SELECTIVE, False), (SELECTIVE, -1),
                                         (SELECTIVE, len(TIMES)-1)])
def test_invalid_request(policy, tick):
    with pytest.raises(ValueError, match="invalid forecast request"):
        screen_v315(policy, tick, _trials(1., 1.))


@pytest.mark.parametrize("args", [("central", "fixed", "joint", 5), ("moderate", "fixed", SELECTIVE, 5.),
                                  ("fast", "unknown", SELECTIVE, 5), ("bad", "fixed", SELECTIVE, 10)])
def test_invalid_run(args):
    with pytest.raises(ValueError, match="unsupported"):
        margin_run_v315(*args)


def test_live_selective_forecasts_and_serialized_replay():
    trace = margin_run_v315("moderate", "fixed", SELECTIVE, 5)
    stored = json.loads(json.dumps(trace, allow_nan=False))
    assert replay_margin_v315(stored) == trace
    assert stored["cutoff"] == CUTOFF and stored["forecasts"]
    assert compact_margin_v315(stored)["forecasts"][0]["tick"] == 0
    previews = iter(stored["forecasts"])
    for tick, checkpoint in enumerate(stored["prefix"]):
        if "birth" not in checkpoint:
            continue
        birth = checkpoint["birth"]
        decision = screen_v315(SELECTIVE, tick, birth["trials"])
        if not decision["ticks"]:
            assert birth["selected"] == decision["slots"][0]
            continue
        preview = next(previews)
        branches = preview["branches"]
        assert preview["tick"] == tick
        assert [b["slot"] for b in branches] == decision["slots"]
        assert all(len(b["steps"]) == decision["ticks"] for b in branches)
        assert birth["selected"] == preview["selected"] == choose_v314(branches, decision["ticks"])
        chosen = next(b for b in branches if b["slot"] == birth["selected"])
        assert checkpoint["after"] == chosen["steps"][0]["before"]
        assert checkpoint["after"]["time_au"] == TIMES[tick]
    assert next(previews, None) is None

    preview = stored["forecasts"][0]
    loser = next(b for b in preview["branches"] if b["slot"] != preview["selected"])
    loser["steps"][-1]["midpoint_tdse_defect_norm"] += 1e-6
    with pytest.raises(ValueError, match="fingerprint"):
        replay_margin_v315(stored)
    stored.pop("fingerprint")
    stored["fingerprint"] = stable_hash_v294(stored)
    with pytest.raises(ValueError, match="inconsistent preview"):
        compact_margin_v315(stored)
    with pytest.raises(ValueError, match="replay mismatch"):
        replay_margin_v315(stored)


def test_skip_avoids_actual_preview_work(monkeypatch):
    def forbidden(*args):
        pytest.fail("unexpected preview solve")

    monkeypatch.setattr("gaussian_dynamics.v315_margin._preview", forbidden)
    trace = margin_run_v315("fast", "moving", SELECTIVE, 5)
    assert compact_margin_v315(trace)["forecasts"] == []
