"""Design invariants and live propagation checks for the second child."""
from dataclasses import replace
import json

import numpy as np
import pytest

from gaussian_dynamics import v311_births as study
from gaussian_dynamics.molecular_midpoint_v302 import _state_from_payload
from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v308_basis import GRID
from gaussian_dynamics.v308_reference import initial
from gaussian_dynamics.v310_benchmark import _lifecycle, _solver
from gaussian_dynamics.v310_matched import SLOTS, SCHEDULES
from gaussian_dynamics.v311_projection import birth_transfer_v311


def test_one_control_at_a_time():
    assert sorted(study.SWAP) == sorted(SLOTS)
    assert [i for i in range(6) if SLOTS[i] != study.SWAP[i]] == [1, 5]
    assert [i for i in range(6) if study.CLOSER[i] != study.SWAP[i]] == [2]
    assert study.CLOSER[2] == "position:-2"
    times, slots = study.PLANS["advance_one"]
    assert times == (0, 1, 9, 10, 11, 12) and slots == study.CLOSER
    for clock, indices in SCHEDULES.items():
        assert study.PLANS["swap_"+clock] == (indices, study.SWAP)
        assert study.PLANS["closer_"+clock] == (indices, study.CLOSER)


@pytest.mark.parametrize("args", [
    ("central", "fixed", "early", 5), ("central", "fixed", "swap_early", True),
    ("central", "unknown", "swap_early", 5), ("central", "moving", "advance_one", 0),
])
def test_identity_is_closed(args):
    with pytest.raises(ValueError):
        study.birth_run_v311(*args)


def test_actual_paired_trace_and_rehashed_tampering(monkeypatch, tmp_path):
    job = ("central", "fixed", "advance_one", 5)
    monkeypatch.setattr(study, "JOBS", (job,))
    row, = study.birth_rows_v311(workers=1, trace_directory=tmp_path)
    assert row["replayed"] and _lifecycle(row, plan=study.PLANS["advance_one"]) and _solver(row)
    assert not _lifecycle(row, plan=study.PLANS["closer_delayed"])
    trace = json.loads(next(tmp_path.glob("*.json")).read_text())
    assert trace["fingerprint"] == row["trace_fingerprint"]
    for name, branch in trace["tails"].items():
        first = branch["path"][0]["propagations"][0]
        assert first["before"] == row["fork"]
        assert first["midpoint_metric_rank"] == (60 if name == "parent" else 64)
    before, after = (_state_from_payload(row["arrival"][k]) for k in ("before", "after"))
    assert before.time_au == after.time_au == .005
    coeff = after.coefficients.copy()
    coeff[-1, 0] = 1e-12
    with pytest.raises(ValueError, match="zero-amplitude"):
        birth_transfer_v311(before, replace(after, coefficients=coeff), GRID, None, initial(GRID.x, .1, .3))
    assert np.all(after.coefficients[-1] == 0)
    trace["prefix"][1]["birth"]["selected"] = "momentum:-3"
    with pytest.raises(ValueError, match="fingerprint"):
        study.replay_births_v311(trace)
    del trace["fingerprint"]
    trace["fingerprint"] = stable_hash_v294(trace)
    with pytest.raises(ValueError, match="replay"):
        study.replay_births_v311(trace)
