"""Live asymmetric dynamics, strict clock, independent ordering and replay."""
import json

import pytest

from gaussian_dynamics import v312_clock as clock
from gaussian_dynamics import v313_joint as joint
from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v313_benchmark import _history
from gaussian_dynamics.v313_examples import candidate_examples_v313


@pytest.mark.parametrize("case,frame,plan,n", [
    ("unknown", "fixed", "joint", 5), ("reverse", "unknown", "joint", 5),
    ("central", "moving", "adaptive", 5), ("central", "fixed", "joint", 1),
    ("central", "fixed", "joint", 5.), ("central", "fixed", "joint", True)])
def test_bad_identity(case, frame, plan, n):
    with pytest.raises(ValueError):
        joint.joint_run_v313(case, frame, plan, n)


def test_live_reverse_all_six_choices_and_replay(tmp_path):
    row = joint._job(("reverse", "fixed", "joint", 5), tmp_path)
    trace = json.loads(next(tmp_path.glob("*.json")).read_text())
    assert row["replayed"] and _history(row, joint.PLANS["joint"]) is not None
    assert row["epsilon"] == 5e-6 and row["initial"] == [.4, -.55]
    assert [b["winner"]["slot"] for b in row["births"]] == [
        "momentum:-1", "position:+1", "momentum:+1", "position:-1", "momentum:-2", "position:+2"]
    assert row["arms"]["parent"]["mask"] == [True] + [False]*6
    assert len(list(candidate_examples_v313(trace))) == 57
    eta, used = 0., set()
    for tick, cp in enumerate(trace["prefix"]):
        if tick:
            step, = cp["propagations"]
            assert step["midpoint_metric_rank"] == 8*(len(used)+1)+4
            eta += step["dt"] * step["midpoint_tdse_defect_norm"]
        due = (tick == 0 or (eta > 5e-6 and tick < 65 and len(used) < 6))
        assert ("birth" in cp) == due
        if due:
            event = cp["birth"]
            assert not any(t["slot"] in used for t in event["trials"])
            eligible = [t for t in event["trials"] if t["reason"] in ("admitted", "not_selected")]
            # Independent enlarged-solve comparison on a case without ties.
            assert event["selected"] == max(eligible, key=lambda t: t["measured_gain"])["slot"]
            used.add(event["selected"])
            eta = 0.
    assert len(used) == 6
    # Check both sides of the fork. A valid step on its own can still use
    # the wrong solve settings for a controlled comparison.
    for cp in (trace["prefix"][1], trace["tails"]["parent"]["path"][-1]):
        step = cp["propagations"][0]
        original = step["settings"]
        assert original["absolute_tolerance"] == 1e-12 and original["relative_tolerance"] == 1e-11
        step["settings"] = dict(original, absolute_tolerance=2e-10)
        with pytest.raises(ValueError, match="midpoint solver"):
            joint._compact_joint(trace)
        step["settings"] = original
    # Changing even a non-winner must invalidate full simulation replay.
    trace["prefix"][0]["birth"]["trials"][1]["predicted_gain"] += 1e-13
    with pytest.raises(ValueError, match="fingerprint"):
        joint.replay_joint_v313(trace)
    trace.pop("fingerprint")
    trace["fingerprint"] = stable_hash_v294(trace)
    with pytest.raises(ValueError, match="replay"):
        joint.replay_joint_v313(trace)


def test_ranking_never_forces_an_ineligible_child(monkeypatch):
    from types import SimpleNamespace

    trials = []

    def grow(state, bridge, mask, used, *, required_slot):
        assert required_slot is None
        trials.append(set(used))
        return SimpleNamespace(ngaussian=2), dict(selected=None if used else "position:-1")

    def advance(state, bridge, meta, end, n):
        delta = .01 if end == .001 else 0.
        return state, meta, dict(propagations=[dict(dt=.001, midpoint_tdse_defect_norm=delta)])

    monkeypatch.setattr(clock, "_grow", grow)
    monkeypatch.setattr(clock, "_advance", advance)
    monkeypatch.setattr(clock, "_checkpoint", lambda state, meta, record: record)
    with pytest.raises(ValueError, match="unmatched packet count"):
        clock._clock_path(None, None, 5, 5e-6, None, None, paired=False)
    assert trials == [set()] + [{"position:-1"}]*64


def test_mesh_dispatch(monkeypatch, tmp_path):
    with pytest.raises(ValueError, match="workers"):
        joint.joint_rows_v313(workers=0)
    (tmp_path / "previous.json").write_text("preserve")
    with pytest.raises(ValueError, match="empty"):
        joint.joint_rows_v313(workers=1, trace_directory=tmp_path)

    def dispatch(worker, jobs, workers, directory):
        assert worker is joint._job and [j[-1] for j in jobs] == [20]*32 + [10]*32 + [5]*32
        return list(jobs)

    monkeypatch.setattr(joint, "_run_pairs", dispatch)
    assert joint.joint_rows_v313() == list(joint.JOBS)
