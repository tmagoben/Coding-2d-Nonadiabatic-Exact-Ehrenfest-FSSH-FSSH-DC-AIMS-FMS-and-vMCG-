"""Independent full-spinor checks of the endpoint projection diagnostic."""
from dataclasses import replace
import json
from pathlib import Path

import numpy as np
import pytest

from gaussian_dynamics.analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from gaussian_dynamics.curved_basis_adaptation_v292 import _gaussian_value
from gaussian_dynamics.molecular_midpoint_v302 import _state_from_payload
from gaussian_dynamics.v308_basis import GRID
from gaussian_dynamics.v308_reference import CASES, COMMON, REFERENCE_STEPS, fd, sine_split
from gaussian_dynamics.v308_spatial import physical_field_v308
from gaussian_dynamics.v311_projection import projection_errors_v311


@pytest.fixture(scope="module")
def endpoint():
    path = Path(__file__).resolve().parents[1] / "results/v0310_matched_soc_evidence.json"
    row = next(r for r in json.loads(path.read_text())["rows"]
               if (r["case"], r["frame"], r["timing"], r["substeps"]) == ("central", "moving", "delayed", 20))
    return _state_from_payload(row["arms"]["child"]["state"]), analytic_soc_fixture_v307()[3]


@pytest.mark.parametrize("grid", [GRID, COMMON])
def test_moving_endpoint_against_full_complex_spinor_fit(endpoint, grid):
    state, gauge = endpoint
    q, p = CASES["central"]
    ref = fd(grid, q, p) if grid == GRID else sine_split(grid, q, p, REFERENCE_STEPS)
    # Fit all 28 complex coefficients in the local electronic frames at once.
    phi = np.stack([_gaussian_value(state, i, grid.x[:, None]) for i in range(7)], axis=1)
    rotations = np.stack([gauge.matrix(center) for center in state.q])
    block = np.sqrt(grid.h) * np.einsum("mi,iab->maib", phi, rotations).reshape(-1, 28)
    y = np.sqrt(grid.h) * ref.ravel()
    coeff, _, rank, singular = np.linalg.lstsq(block, y, rcond=None)
    fit, actual = block @ coeff, block @ state.coefficients.ravel()
    out = projection_errors_v311(state, grid, gauge, ref)
    assert 4 * out["rank"] == rank == 28
    assert out["condition"] == pytest.approx(singular[0]/singular[-1], rel=1e-12)
    for key, vector in (("total", actual-y), ("floor", fit-y), ("in_span", actual-fit)):
        assert out[key] == pytest.approx(np.linalg.norm(vector), rel=0, abs=2e-14)
    assert 0 <= out["closure"] < 1e-17


def test_pure_phase_error_is_entirely_in_span_in_both_gauges(endpoint):
    state, gauge = endpoint
    fixed = replace(state, coefficients=[gauge.matrix(q) @ c for q, c in zip(state.q, state.coefficients)])
    field = physical_field_v308(fixed, GRID.x, None)
    expected = np.sqrt(2 * GRID.h) * np.linalg.norm(field)
    for source, transform in ((fixed, None), (state, gauge)):
        out = projection_errors_v311(source, GRID, transform, 1j*field)
        assert out["floor"] < 2e-14
        assert out["in_span"] == pytest.approx(expected, rel=1e-13)


def test_orthogonal_perturbation_changes_only_floor(endpoint):
    state, gauge = endpoint
    field = physical_field_v308(state, GRID.x, gauge)
    phi = np.stack([_gaussian_value(state, i, GRID.x[:, None]) for i in range(7)], axis=1)
    # The last complete QR column on eight nodes is orthogonal to all seven packets.
    nodes = slice(51, 59)
    direction = np.linalg.qr(phi[nodes], mode="complete")[0][:, -1]
    field[nodes, 3] += 0.01 * direction / np.sqrt(GRID.h)
    out = projection_errors_v311(state, GRID, gauge, field)
    assert out["in_span"] < 2e-14
    assert out["floor"] == pytest.approx(0.01, rel=0, abs=2e-14)


def test_duplicate_geometry_and_invalid_references_fail_closed(endpoint):
    state, gauge = endpoint
    ref = physical_field_v308(state, GRID.x, gauge)
    duplicate = replace(state)
    for name in ("q", "p", "width_matrices", "chirp_matrices"):
        getattr(duplicate, name)[1] = getattr(state, name)[0]
    for source, target in ((duplicate, ref), (state, ref[:, :3]), (state, np.full_like(ref, np.nan))):
        with pytest.raises(ValueError):
            projection_errors_v311(source, GRID, gauge, target)
