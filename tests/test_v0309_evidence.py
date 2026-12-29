"""Recompute physical observables, history matching and independent rejection checks."""
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest

from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v308_reference import CASES
from gaussian_dynamics.v309_benchmark import (
    JOBS, SCHEMA, _inspect_path, _solver, _valid_lifecycle, audit_moving_v309, run_v309_campaign,
)


@pytest.fixture(scope="module")
def evidence():
    path = Path(__file__).resolve().parents[1] / "results/v0309_moving_soc_evidence.json"
    return json.loads(path.read_text())


def _reseal(row):
    row.pop("fingerprint")
    row["fingerprint"] = stable_hash_v294(row)


def test_recompute_all_endpoints_and_refinement(evidence):
    assert evidence["schema"] == SCHEMA and len(evidence["rows"]) == len(JOBS) == 36
    assert not any(evidence[k] for k in ("continuum_certified", "dataset_certified", "training_eligible"))
    data, gates = audit_moving_v309(evidence["rows"])
    assert gates == evidence["gates"] and all(gates.values()) and evidence["passed"]
    assert sum(r["diagnostics"]["microsteps"] for r in evidence["rows"]) == 7280
    for case, group in data.items():
        for policy, metrics in group.items():
            stored = evidence["measurements"][case][policy]
            for job, endpoints in metrics["endpoints"].items():
                for name, entry in endpoints.items():
                    assert stored["endpoints"][job][name] == pytest.approx(entry, abs=1e-11, rel=0)
            for key in ("gauge_errors", "timestep_differences", "observed_orders"):
                for name, values in metrics[key].items():
                    np.testing.assert_allclose(values, stored[key][name], atol=1e-4 if key == "observed_orders" else 1e-11, rtol=0)
            assert all(1.98 < order < 2.02 for order in metrics["observed_orders"].values())


def test_active_child_moves_while_dormant_shape_stays_exact(evidence):
    for row in evidence["rows"]:
        q0, p0 = CASES[row["case"]]
        for tail in row["tails"].values():
            state = tail["state"]
            assert abs(state["q"][0][0]-q0) > .01
            if row["policy"] == "early":
                assert state["q"][1] == [q0]
                assert state["p"][1][0] == p0 + np.sqrt(1.1)
                assert state["width_matrices"][1] == [[1.1]]
                assert state["chirp_matrices"][1] == [[.08]]
            else:
                assert abs(state["q"][1][0]-q0) > .1
            assert np.linalg.norm(np.array(state["coefficients_real"][1])
                                  + 1j*np.array(state["coefficients_imag"][1])) > .001


def test_missing_or_changed_evidence_is_rejected(evidence):
    rows = deepcopy(evidence["rows"])
    with pytest.raises(ValueError, match="incomplete"):
        audit_moving_v309(rows[:-1])
    rows[0]["replayed"] = False
    with pytest.raises(ValueError, match="integrity"):
        audit_moving_v309(rows)
    _reseal(rows[0])
    _, gates = audit_moving_v309(rows)
    assert not gates["full_replay"]


def test_resealed_history_mismatch_suppresses_order(evidence):
    rows = deepcopy(evidence["rows"])
    early = next(r for r in rows if r["policy"] == "early")
    early["masks"][4][1] = True
    _reseal(early)
    data, gates = audit_moving_v309(rows)
    assert not gates["lifecycle"] and not gates["central/early:matched_history"]
    assert not gates["central/early:time_refinement"]
    assert all(x is None for x in data["central"]["early"]["observed_orders"].values())


def test_resealed_physical_change_cannot_pass_by_reusing_stored_scores(evidence):
    rows = deepcopy(evidence["rows"])
    rows[0]["tails"]["keep"]["state"]["coefficients_real"][0][0] += .01
    _reseal(rows[0])
    _, gates = audit_moving_v309(rows)
    assert not gates["central/two:physical_gauge"] and not gates["central/two:references"]


def test_veto_loss_condition_and_rank_are_checked(evidence):
    original = next(r for r in evidence["rows"] if r["policy"] == "delayed")
    veto = original["trials"][0]
    assert veto["action_error"] > .01 and veto["state_loss"] < 2e-7
    for change in ({"reason": "not_selected"}, {"action_error": 0.}, {"state_loss": 3e-7},
                   {"energy_jump_hartree": -4e-6}):
        row = deepcopy(original)
        row["trials"][0].update(change)
        assert not _valid_lifecycle(row)
    for change in ({"condition": 5.1e9}, {"block_rank": 7}, {"rank": 18}, {"measured_gain": 0.}):
        row = deepcopy(original)
        row["births"][0]["winner"].update(change)
        assert not _valid_lifecycle(row)
    for key in original["diagnostics"]:
        row = deepcopy(original)
        row["diagnostics"][key] = 1e12
        assert not _solver(row)


def test_incomplete_microstep_receipts_fail():
    with pytest.raises(ValueError, match="mesh mismatch"):
        _inspect_path({}, {}, [{"after": {"time_au": .005}, "propagations": []}], [.005], 5)


def test_workers_and_trace_directory_fail_closed(tmp_path):
    with pytest.raises(ValueError, match="workers"):
        run_v309_campaign(workers=True)
    (tmp_path/"keep").touch()
    with pytest.raises(ValueError, match="empty"):
        run_v309_campaign(trace_directory=tmp_path)
