"""Cross-check the batched straight-path backend against the original implementation."""
from dataclasses import replace

import numpy as np
import pytest

from gaussian_dynamics.analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from gaussian_dynamics.analytic_soc_bridge_v308 import PreparedSOCBridgeV308
from gaussian_dynamics.correlated_gaussian_tdvp_v270 import CorrelatedGaussianSpinorStateV270
from gaussian_dynamics.curved_geometry_v293 import (
    ConnectionFieldV293, PolylinePathV293, straight_path_v293, wilson_path_v293,
)
from gaussian_dynamics.molecular_hamiltonian_v301 import build_molecular_tdvp_snapshot_v301
from gaussian_dynamics.v308_spatial import physical_field_v308


def test_one_ulp_grid_section_is_transported_without_snapping():
    start = np.array([-.25])
    end = np.nextafter(start, 0.)
    visited = []

    def segment(a, b):
        visited.append(float((b-a)[0]))
        return np.eye(1)

    conn = ConnectionFieldV293(1, 1, lambda q: np.zeros((1, 1, 1)), segment_transport=segment)
    for point in (start, end):
        wilson_path_v293(conn, straight_path_v293(start, point))
    assert visited == [(end-start)[0]]
    with pytest.raises(ValueError, match="zero-length"):
        PolylinePathV293(np.array([start, start, [1.]])).validate()


@pytest.mark.parametrize("moving", [False, True])
@pytest.mark.parametrize("mask", [[True, False], [True, True]])
def test_prepared_two_packet_tdvp_matches_pointwise(moving, mask):
    _, original, grid, gauge, config = analytic_soc_fixture_v307(moving=moving)
    prepared = PreparedSOCBridgeV308(config, gauge if moving else None, grid.axes[0])
    state = CorrelatedGaussianSpinorStateV270(
        [[-.7], [.8]], [[.3], [-.2]], [[[1.3]], [[1.1]]], [[[.07]], [[-.02]]],
        [[.8, .1j, .05, .03j], [.05j, .2, .07j, .01]],
    ).normalized()
    a = build_molecular_tdvp_snapshot_v301(state, original, grid, active_shape_mask=mask)
    b = build_molecular_tdvp_snapshot_v301(state, prepared, prepared.grid, active_shape_mask=mask)
    assert prepared.grid.fingerprint != grid.fingerprint
    np.testing.assert_allclose(b.psi, a.psi, atol=1e-14, rtol=0)
    np.testing.assert_allclose(b.hpsi, a.hpsi, atol=1e-13, rtol=0)
    np.testing.assert_allclose(b.snapshot.jacobian, a.snapshot.jacobian, atol=1e-13, rtol=0)
    np.testing.assert_allclose(b.snapshot.velocity, a.snapshot.velocity, atol=2e-10, rtol=0)
    physical = np.array([gauge.matrix(x) @ v for x, v in zip(grid.quadrature.points, a.psi)]) if moving else a.psi
    np.testing.assert_allclose(physical_field_v308(state, grid.axes[0], prepared.gauge),
                               physical, rtol=0, atol=1e-14)


@pytest.mark.parametrize("moving", [True, False])
def test_prepared_provider_and_grid_mutation_fail_closed(moving, monkeypatch):
    state, _, grid, gauge, config = analytic_soc_fixture_v307(moving=moving)
    bridge = PreparedSOCBridgeV308(config, gauge if moving else None, grid.axes[0])
    base = bridge.provider.base_provider if moving else bridge.provider
    for name, value in (("config", replace(config, mass=3.)), ("components", lambda q: None),
                        ("evaluate_snapshot", lambda q: None)):
        with monkeypatch.context() as patch:
            patch.setattr(base, name, value)
            with pytest.raises(ValueError, match="changed"):
                build_molecular_tdvp_snapshot_v301(state, bridge, bridge.grid)
    bridge.grid.matrix.data.setflags(write=True)
    bridge.grid.matrix.data[0] += 1.
    with pytest.raises(ValueError, match="grid changed"):
        build_molecular_tdvp_snapshot_v301(state, bridge, bridge.grid)
