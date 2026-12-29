"""Prospective coefficient-only dictionary selection and physical SOC outcomes."""
import json

import numpy as np
import pytest

from gaussian_dynamics.v308_basis import _nested_spaces, _removals, run_basis_study_v308


def test_complex_defect_selection_removes_parent_span_and_ignores_energy_origin():
    # The candidate containing the largest raw overlap with H psi is redundant
    # along the parent. Only the other candidate captures the imaginary component.
    a, b, c = np.split(np.eye(12, dtype=complex), 3, axis=1)
    blocks = np.array([a, 10*a+b, c])
    for shift in (0., 100.):
        action = (1+shift)*a[:, 0] + 2*b[:, 1] + 3j*c[:, 3]
        rows = list(_nested_spaces(blocks, action, 2))
        q, winner = rows[-1]
        assert winner["selected"] == 2
        assert winner["rank"] == 8
        assert winner["initial_defect"] == pytest.approx(2.)
        np.testing.assert_allclose(q @ (q.conj().T @ action), action - 2*b[:, 1], atol=1e-12)


def test_full_block_rank_and_condition_are_required():
    a, b = np.split(np.eye(8), 2, axis=1)
    action = b[:, 0]
    blocks = np.array([a, a, a+1e-8*b, b])
    assert list(_nested_spaces(blocks, action, 2))[-1][1]["selected"] == 3
    with pytest.raises(ValueError, match="full-rank"):
        list(_nested_spaces(blocks[:3], action, 2))
    with pytest.raises(ValueError, match="finite"):
        list(_nested_spaces(blocks, action*np.nan, 2))


def test_reduced_action_reprojects_the_state_and_uses_the_full_energy_origin():
    blocks = np.array(np.split(np.eye(8), 2, axis=1))
    psi = blocks[0, :, 0] + .25*blocks[1, :, 0]
    h = np.zeros((8, 8))
    h[0, 4] = h[4, 0] = 1.
    # The full energy is 8/17. In the two populated directions the full
    # centered action is (-15/68, 15/17), the reduced one is (-8/17, 0).
    expected = np.hypot(.25, 15/17) / np.hypot(15/68, 15/17)
    for shift in (0., -12.):
        result = _removals(blocks, [0, 1], psi, h + shift*np.eye(8))
        trial, = result["trials"]
        assert trial["state_loss"] == pytest.approx(1/17)
        assert trial["action_error"] == pytest.approx(expected)
    with pytest.raises(ValueError, match="undefined"):
        _removals(blocks, [0, 1], psi, np.eye(8))


def test_native_fixed_geometry_soc_budget_study():
    evidence = run_basis_study_v308()
    json.dumps(evidence, allow_nan=False)
    assert evidence["passed"] and all(evidence["gates"].values())
    assert not any(evidence[k] for k in ("continuum_certified", "dataset_certified", "training_eligible"))
    assert evidence["budgets"] == [1, 2, 4, 8]
    for name, error in (("central", 1.747928e-4), ("displaced", 2.484877e-4)):
        case = evidence["cases"][name]
        assert max(case["gauge_differences"]) < 1e-10
        assert case["pruning_gauge_difference"] < 1e-10
        for frame in ("fixed", "moving"):
            rows = case[frame]
            assert len({r["selected"] for r in rows}) == len(rows) == 8
            assert [r["packets"] for r in rows if "reference_error" in r] == evidence["budgets"]
            assert rows[-1]["reference_error"] == pytest.approx(error, rel=1e-5)
            assert rows[-1]["rank"] == 32
            assert rows[-1]["triplet_population"] > 1e-4
            pruning = rows[-1]["pruning"]
            assert pruning["energy_shift_difference"] < 1e-10
            assert [t["removed"] for t in pruning["trials"]] == [r["selected"] for r in rows[1:]]
            assert pruning["state_only"] == ([5, 10] if name == "central" else [10, 12])
            assert pruning["dual_budget"] == ([] if name == "central" else [12])
            veto = next(t for t in pruning["trials"] if t["removed"] == 10)
            assert veto["coefficient_norm_squared"] < 2e-6
            assert veto["state_loss"] < 2e-7 and veto["action_error"] > .01
