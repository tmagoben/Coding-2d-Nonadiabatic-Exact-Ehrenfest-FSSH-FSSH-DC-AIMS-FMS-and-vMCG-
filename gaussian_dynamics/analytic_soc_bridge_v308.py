"""Batched straight Wilson sections on one audited analytic SOC grid.

Only the constant-connection fixture has W(R <- q) = G(R)^dagger G(q).
Keep the v0.30.7 pointwise implementation as an independent comparison.
"""
import hashlib

import numpy as np

from .analytic_soc_bridge_v307 import AnalyticSOCFrameBridgeV307
from .curved_basis_adaptation_v292 import _gaussian_value
from .molecular_frame_bridge_v300 import _hash_v300
from .molecular_hamiltonian_v301 import build_molecular_grid_hamiltonian_v301


def _grid_digest(grid):
    """Bind the sampled operator, quadrature and fingerprints without resampling."""
    digest = hashlib.sha256()
    digest.update(grid.fingerprint.encode())
    for fingerprint in grid.point_fingerprints:
        digest.update(fingerprint.encode())
    for a in (*grid.axes, grid.quadrature.points, grid.quadrature.weights,
              grid.mass_matrix, grid.electronic_blocks, grid.matrix.data,
              grid.matrix.indices, grid.matrix.indptr):
        digest.update(str((a.shape, a.dtype)).encode())
        digest.update(a.tobytes())
    return digest.digest()


class PreparedSOCBridgeV308(AnalyticSOCFrameBridgeV307):
    """Assemble one stationary grid with the original node and link audits."""

    def __init__(self, config, gauge, axis):
        super().__init__(config, gauge)
        self.bridge_fingerprint = _hash_v300({
            "schema": "gnd-batched-analytic-soc-v0.30.8-dev",
            "parent": self.bridge_fingerprint,
        })
        self.grid = build_molecular_grid_hamiltonian_v301(self, (axis,))
        self._seal = _grid_digest(self.grid)
        self._connection = self.connection_field()
        self._binding = self._provider_binding()

    def _provider_binding(self):
        base = self.provider if self.gauge is None else self.provider.base_provider
        return (self.provider, self.provider_fingerprint, self.provider.evaluate_snapshot,
                base, base.evaluate_snapshot, base.components, base.provenance.fingerprint(),
                self.operator_point, self.evaluate_snapshot)

    def prepared_tdvp_inputs(self, state, grid, active_shape_mask):
        self._check_identity()
        if self._provider_binding() != self._binding:
            raise ValueError("prepared SOC provider changed")
        if grid is not self.grid or _grid_digest(grid) != self._seal:
            raise ValueError("prepared SOC grid changed")
        state.validate(require_normalized=False)
        if (state.ndim, state.nstate) != (1, 4):
            raise ValueError("expected a one-dimensional four-state spinor")
        quad = grid.quadrature
        phi = np.empty((quad.npoint, 4, state.ngaussian, 4), complex)
        for i, q in enumerate(state.q):
            g = _gaussian_value(state, i, quad.points)
            if self.gauge is None:
                w = np.eye(4)
            else:
                # The common phase offset cancels. This factorization avoids
                # a 4x4 matrix exponential per grid point per tangent.
                u = self.gauge.U0
                phase = np.exp(1j * (q - quad.points) * self.gauge.phase_gradient[:, 0])
                w = u.conj().T @ (phase[:, :, None] * u)
            phi[:, :, i, :] = g[:, None, None] * w
        psi = np.einsum("nsia,ia->ns", phi, state.coefficients, optimize=True)
        j = self._jacobian_from_basis(state, quad, phi, active_shape_mask)
        return self._connection, psi, j
