"""Guarded removal tests with a moving parent and three dormant spinors."""
from dataclasses import replace

import numpy as np
import pytest
from scipy.sparse import eye

from gaussian_dynamics.analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from gaussian_dynamics.curved_basis_adaptation_v292 import CurvedBasisSettingsV292
from gaussian_dynamics.molecular_hamiltonian_v301 import build_molecular_tdvp_snapshot_v301
from gaussian_dynamics.molecular_pruning_v309 import prune_molecular_packet_v309
from gaussian_dynamics.v308_spatial import physical_field_v308


META = dict(packet_ids=["g000000", "near", "left", "right"], packet_ages=[4, 3, 2, 1],
            active_shape_mask=[True, False, False, False], next_packet_serial=9)
ARRAYS = ("q", "p", "coefficients", "width_matrices", "chirp_matrices")


def _fixture(moving):
    initial, bridge, grid, gauge, _ = analytic_soc_fixture_v307(moving=moving)
    state = replace(initial, **{k: np.repeat(getattr(initial, k), 4, axis=0) for k in ARRAYS})
    state.q[1:, 0] += [.25, .3, -.4]
    state.p[1:, 0] += [-1., -4., 4.]
    for i in range(1, 4):
        c = np.array([1e-6, 0., 0., 0.])
        state.coefficients[i] = gauge.matrix(state.q[i]).conj().T @ c if moving else c
    return state, bridge, grid


@pytest.fixture(scope="module")
def model():
    return _fixture(False)


def test_smallest_loss_is_vetoed_and_only_minimum_action_change_is_admitted(model):
    state, bridge, grid = model
    result = prune_molecular_packet_v309(*model, **META)
    rows = {t["packet_id"]: t for t in result.receipt["trials"]}
    assert min(rows, key=lambda k: rows[k]["state_loss"]) == "near"
    assert rows["near"]["reason"] == "action_rejected"
    assert rows["near"]["action_error"] > .01 > rows["left"]["action_error"] > rows["right"]["action_error"]
    assert rows["left"]["reason"] == "not_selected" and rows["right"]["reason"] == "admitted"
    meta = result.receipt["after_metadata"]
    assert meta == {k: v[:-1] if isinstance(v, list) else v for k, v in META.items()}

    # Independent real least squares on J avoids the production normal equations.
    def derivative(s, mask):
        ev = build_molecular_tdvp_snapshot_v301(s, bridge, grid, active_shape_mask=mask)
        j = ev.snapshot.jacobian
        y = (-1j * (ev.hpsi - result.receipt["energy_before_hartree"] * ev.psi)
             * np.sqrt(grid.quadrature.weights[:, None])).ravel()
        a = np.vstack([j.real, j.imag])
        return a @ np.linalg.lstsq(a, np.r_[y.real, y.imag], rcond=None)[0]

    before = derivative(state, META["active_shape_mask"])
    after = derivative(result.after, meta["active_shape_mask"])
    error = np.linalg.norm(after - before) / np.linalg.norm(before)
    assert rows["right"]["action_error"] == pytest.approx(error, abs=1e-12, rel=0)


def test_gauge_shift_and_packet_order_preserve_physical_decisions(model):
    state, bridge, grid = model
    fixed = prune_molecular_packet_v309(*model, **META)
    moving = _fixture(True)
    rotated = prune_molecular_packet_v309(*moving, **META)
    shifted_grid = replace(grid, matrix=grid.matrix + 10. * eye(grid.matrix.shape[0]), fingerprint="shifted")
    shifted = prune_molecular_packet_v309(state, bridge, shifted_grid, **META)
    permuted = replace(state, **{k: getattr(state, k)[::-1] for k in ARRAYS})
    reverse = prune_molecular_packet_v309(permuted, bridge, grid, **{
        k: v[::-1] if isinstance(v, list) else v for k, v in META.items()
    })
    x = grid.axes[0]
    expected = physical_field_v308(fixed.after, x, None)
    for result, gauge in ((rotated, moving[1].gauge), (shifted, None), (reverse, None)):
        assert result.receipt["removed_packet_id"] == "right"
        for a, b in zip(fixed.receipt["trials"], result.receipt["trials"], strict=True):
            assert (a["packet_id"], a["reason"]) == (b["packet_id"], b["reason"])
            for key in ("state_loss", "energy_jump_hartree", "action_error"):
                assert a[key] == pytest.approx(b[key], abs=1e-11, rel=0)
        np.testing.assert_allclose(physical_field_v308(result.after, x, gauge), expected, atol=2e-12, rtol=0)


def test_only_old_enough_unprotected_packets_are_tested(model):
    result = prune_molecular_packet_v309(*model, **META, minimum_age=3)
    assert result.after is model[0]
    assert result.receipt["after_metadata"] == META
    assert [t["packet_id"] for t in result.receipt["trials"]] == ["near"]


@pytest.mark.parametrize("overrides,reason", [
    (dict(maximum_projection_loss=1e-14), "projection_rejected"),
    (dict(maximum_event_energy_jump_hartree=1e-9), "energy_rejected"),
])
def test_projection_and_energy_limits_precede_action(model, overrides, reason):
    s = CurvedBasisSettingsV292()
    settings = replace(s, inherited=replace(s.inherited, **overrides))
    result = prune_molecular_packet_v309(*model, **META, settings=settings)
    assert result.after is model[0]
    assert all(t["reason"] == reason and t["action_error"] is None for t in result.receipt["trials"])


def test_null_metric_and_zero_centered_velocity_fail_closed(model):
    state, bridge, grid = model
    with pytest.raises(ValueError, match="full-rank"):
        prune_molecular_packet_v309(*model, **{**META, "active_shape_mask": [True] * 4})
    scalar = replace(grid, matrix=eye(grid.matrix.shape[0]), fingerprint="identity")
    with pytest.raises(ValueError, match="undefined"):
        prune_molecular_packet_v309(state, bridge, scalar, **META)


@pytest.mark.parametrize("overrides", [
    {"minimum_age": True}, {"minimum_age": -1}, {"maximum_action_error": np.nan},
    {"maximum_action_error": False}, {"maximum_action_error": -1.}, {"protected_id": "missing"},
])
def test_pruning_controls_fail_closed(model, overrides):
    with pytest.raises(ValueError):
        prune_molecular_packet_v309(*model, **META, **overrides)
