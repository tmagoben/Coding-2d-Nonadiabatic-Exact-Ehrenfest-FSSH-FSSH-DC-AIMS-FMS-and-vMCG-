"""Independent defect accumulation, guarded admission and actual clock replay."""
import json
import math
from types import SimpleNamespace

import pytest

from gaussian_dynamics import v312_clock as clock
from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294


def _step(dt, defect):
    return dict(dt=dt, midpoint_tdse_defect_norm=defect, scaled_midpoint_residual=.75)


def test_midpoint_integral_and_invalid_ticks():
    steps = [_step(.00025, .02), _step(.00075, .04)]
    assert clock._increment(steps) == pytest.approx(3.5e-5, rel=1e-14, abs=0)
    assert clock._increment([_step(.001, 0.)]) == 0.
    for invalid in ([], steps[:1], [_step(0., .01), _step(.001, 0.)],
                    [_step(.001, -1.)], [_step(.001, math.inf)], [_step(math.nan, .02)]):
        with pytest.raises(ValueError):
            clock._increment(invalid)


def test_strict_crossing_cap_and_fork():
    epsilon = 2e-5
    assert not clock._decision(1, 2, epsilon, epsilon)
    assert clock._decision(1, 2, math.nextafter(epsilon, math.inf), epsilon)
    assert not clock._decision(1, 7, 1., epsilon)
    assert clock._decision(64, 6, 1., epsilon)
    assert not clock._decision(65, 6, 1., epsilon)
    assert not clock._decision(1, 2, 1., None)
    assert clock._decision(3, 2, 0., None)
    assert not clock._decision(3, 7, 1., None)


@pytest.mark.parametrize("policy,n,epsilon", [
    ("unknown", 5, None), ("uniform", 5, 1e-5), ("adaptive", True, None),
    ("adaptive", 6, None), ("adaptive", 5, 0.), ("adaptive", 5, True),
    ("adaptive", 5, math.inf), ("adaptive", 5, math.nan),
    ("original_fixed", 5, 5e-6), ("original_residual", 5, -5e-6),
])
def test_invalid_configuration(policy, n, epsilon):
    with pytest.raises(ValueError):
        clock.clock_run_v312("central", "fixed", policy, n, epsilon=epsilon)


def test_veto_preserves_trigger_and_never_forces_completion(monkeypatch):
    attempts = []

    def grow(state, bridge, mask, used, *, required_slot):
        attempts.append(required_slot)
        return state, dict(selected=required_slot if not used else None)

    def advance(state, bridge, meta, end, n):
        # Only the first tick supplies any defect. A reset on veto prevents retries.
        return state, meta, dict(propagations=[_step(.001, .03 if end == .001 else 0.)])

    monkeypatch.setattr(clock, "_model", lambda *_: (SimpleNamespace(ngaussian=2), None))
    monkeypatch.setattr(clock, "_checkpoint", lambda state, meta, record: record)
    monkeypatch.setattr(clock, "_advance", advance)
    monkeypatch.setattr(clock, "_grow", grow)
    with pytest.raises(ValueError, match="unmatched packet count"):
        clock.clock_run_v312("central", "fixed", "adaptive", 5)
    assert attempts == [clock.CLOSER[0]] + [clock.CLOSER[1]] * 64


@pytest.mark.parametrize("policy,eps,birth_ticks", [
    ("original_fixed", None, [0, 5, 10, 15, 20, 25]),
    ("original_residual", 5e-6, [0, 2, 4, 6, 8, 10]),
])
def test_original_dictionary_uses_its_own_clock_and_parent_only(monkeypatch, policy, eps, birth_ticks):
    def grow(state, bridge, mask, used, *, required_slot):
        return SimpleNamespace(ngaussian=state.ngaussian+1), dict(selected=required_slot)

    def advance(state, bridge, meta, end, n):
        # Each tick contributes 3e-6, crossing 5e-6 after two ticks.
        assert n == 1
        return state, meta, dict(propagations=[_step(.001, .003)])

    def continue_arms(state, bridge, meta, ends, n, arms):
        assert state.ngaussian == 7 and meta["active_shape_mask"] == [True] + [False]*6
        assert arms == ("parent",) and ends[0] == .066 and ends[-1] == .080
        return {"parent": {}}

    bridge = SimpleNamespace(grid=SimpleNamespace(fingerprint="stub"))
    monkeypatch.setattr(clock, "_model", lambda *_: (SimpleNamespace(ngaussian=1), bridge))
    monkeypatch.setattr(clock, "_checkpoint", lambda state, meta, record: record)
    monkeypatch.setattr(clock, "_advance", advance)
    monkeypatch.setattr(clock, "_grow", grow)
    monkeypatch.setattr(clock, "_continue_arms", continue_arms)
    trace = clock.clock_run_v312("central", "fixed", policy, 5)
    births = {i: cp["birth"]["selected"] for i, cp in enumerate(trace["prefix"]) if "birth" in cp}
    assert trace["epsilon"] == eps and list(births) == birth_ticks
    assert list(births.values()) == ["momentum:+1", "position:-1", "momentum:-1",
                                     "position:+1", "momentum:+2", "position:-2"]


def test_live_adaptive_pair_and_resealed_clock_tampering(tmp_path):
    row = clock._job(("central", "fixed", "adaptive", 5), tmp_path)
    trace = json.loads(next(tmp_path.glob("*.json")).read_text())
    assert row["replayed"] and row["trace_fingerprint"] == trace["fingerprint"]
    assert row["substeps"] == trace["substeps"] == 5
    assert row["diagnostics"]["microsteps"] == 65 + 2*15
    assert row["epsilon"] == 2e-5 and not row["vetoes"]
    assert len(trace["prefix"]) == 66 and len(row["increments"]) == 65
    count, eta = 2, 0.
    for tick, cp in enumerate(trace["prefix"][1:], 1):
        step, = cp["propagations"]
        delta = step["dt"] * step["midpoint_tdse_defect_norm"]
        eta += delta
        trigger = count < 7 and tick < 65 and eta > 2e-5
        assert cp["clock"]["search"] is trigger and ("birth" in cp) == trigger
        assert cp["clock"]["accumulated"] == eta and row["increments"][tick-1] == delta
        if trigger:
            assert cp["birth"]["selected"] == clock.CLOSER[count-1]
            for key in ("coefficients_real", "coefficients_imag"):
                assert cp["after"][key] == step["after"][key] + [[0.] * 4]
            count += 1
            eta = 0.
        assert cp["clock"]["remaining"] == eta
    assert count == 7
    for arm, branch in trace["tails"].items():
        start = branch["path"][0]["propagations"][0]
        assert start["before"] == row["fork"]
        assert start["midpoint_metric_rank"] == (60 if arm == "parent" else 64)
    tick = trace["prefix"][1]["clock"]
    for field in ("increment", "remaining", "search", "accumulated"):
        old = tick[field]
        tick[field] = not old if field == "search" else old + 1e-8
        del trace["fingerprint"]
        trace["fingerprint"] = stable_hash_v294(trace)
        with pytest.raises(ValueError):
            clock._compact_clock(trace)
        tick[field] = old
    tick["accumulated"] += 2e-8
    with pytest.raises(ValueError, match="fingerprint"):
        clock.replay_clock_v312(trace)
    del trace["fingerprint"]
    trace["fingerprint"] = stable_hash_v294(trace)
    with pytest.raises(ValueError, match="replay"):
        clock.replay_clock_v312(trace)


def test_parallel_dispatch_preserves_audit_order_and_protects_traces(monkeypatch, tmp_path):
    with pytest.raises(ValueError, match="workers"):
        clock.clock_rows_v312(workers=0)
    keep = tmp_path / "previous.json"
    keep.write_text("previous evidence")
    with pytest.raises(ValueError, match="empty"):
        clock.clock_rows_v312(workers=1, trace_directory=tmp_path)
    assert keep.read_text() == "previous evidence"

    def dispatch(worker, jobs, workers, directory):
        assert worker is clock._job and workers == 3
        assert [j[-1] for j in jobs] == [20]*28 + [10]*28 + [5]*28
        return list(jobs)

    monkeypatch.setattr(clock, "_run_pairs", dispatch)
    assert clock.clock_rows_v312(workers=3) == list(clock.JOBS + clock.ORIGINAL_JOBS)
