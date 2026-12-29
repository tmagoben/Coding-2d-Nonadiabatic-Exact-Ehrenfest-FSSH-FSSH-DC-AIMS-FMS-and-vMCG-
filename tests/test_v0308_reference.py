"""Independent electronic, kinetic, quadrature and endpoint checks."""
import numpy as np
import pytest
from scipy.linalg import expm

from gaussian_dynamics.analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from gaussian_dynamics.v308_reference import (
    CASES, T, Grid, domain_difference, fd, hamiltonian, indices, initial, norm,
    potential, reference_refinement_v308, run, sine_split, spatial_difference, triplet,
)


@pytest.mark.parametrize("soc", [True, False])
def test_hermiticity_and_even_electron_time_reversal(soc):
    v = potential(np.linspace(-2, 2, 7), soc)
    j = np.array([[1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0], [0, 1, 0, 0]])
    np.testing.assert_allclose(v, v.conj().transpose(0, 2, 1), rtol=0, atol=1e-14)
    np.testing.assert_allclose(j @ v.conj() @ j.T, v, rtol=0, atol=1e-14)
    h = hamiltonian(Grid(3.5, .5), soc).toarray()
    np.testing.assert_allclose(h, h.conj().T, rtol=0, atol=1e-14)


def test_kinetic_dirichlet_no_wrap():
    grid = Grid(3.5, .5)
    h = hamiltonian(grid, False).toarray()
    np.testing.assert_array_equal(grid.x, np.linspace(-3, 3, 13))
    assert h[0, 4] == -1 and h[0, -4] == 0
    assert h[0, 0].real == pytest.approx(2 + potential(grid.x, False)[0, 0, 0].real)


@pytest.mark.parametrize("moving", [False, True])
def test_sparse_oracle_matches_dense_native_hamiltonian_in_both_frames(moving):
    grid = Grid(3.5, .5)
    _, _, native, gauge, _ = analytic_soc_fixture_v307(moving=moving)
    transform = np.array([gauge.matrix([x]) if moving else np.eye(4) for x in grid.x])
    psi = initial(grid.x, *CASES["displaced"])
    local = np.einsum("nji,nj->ni", transform.conj(), psi)
    evolved = expm(-1j*T*native.matrix.toarray()) @ local.ravel()
    physical = np.einsum("nij,nj->ni", transform, evolved.reshape(-1, 4))
    np.testing.assert_allclose(fd(grid, *CASES["displaced"]), physical, rtol=0, atol=2e-13)


@pytest.mark.parametrize("L,h", [(0, .5), (3.5, 0), (np.nan, .5), (3.5, .3)])
def test_bad_grid(L, h):
    with pytest.raises(ValueError):
        Grid(L, h)


@pytest.mark.parametrize("steps", [0, -1, 1.5, True])
def test_invalid_sine_steps(steps):
    with pytest.raises(ValueError):
        sine_split(Grid(2, .5), .1, .3, steps)


def test_nested_restriction_and_zero_extension_are_distinct():
    a, b, c = Grid(2, .5), Grid(2, .25), Grid(3, .5)
    fa, fb, fc = [initial(g.x, .1, .3) for g in (a, b, c)]
    assert spatial_difference(a, fa, b, fb) == 0
    exterior = np.ones(len(c.x), bool)
    exterior[indices(a, c)] = False
    assert domain_difference(a, fa, c, fc) == pytest.approx(norm(fc[exterior], c.h))
    with pytest.raises(ValueError):
        indices(a, Grid(2, .4))
    with pytest.raises(ValueError):
        spatial_difference(a, fa, c, fc)
    with pytest.raises(ValueError):
        domain_difference(a, fa, b, fb)
    with pytest.raises(ValueError):
        spatial_difference(a, fa[:, :1], b, fb)


def test_sampled_norm_is_preserved_without_grid_normalization_and_soc_off_stays_singlet():
    grid = Grid(3.5, .5)
    q, p = CASES["displaced"]
    sampled = norm(initial(grid.x, q, p), grid.h)
    assert sampled < 1 - 1e-6
    for out in (fd(grid, q, p, False), sine_split(grid, q, p, 10, False)):
        assert triplet(out, grid.h) < 1e-20
        assert norm(out, grid.h) == pytest.approx(sampled, abs=1e-12, rel=0)
    with pytest.raises(ValueError):
        triplet(np.zeros_like(out), grid.h)


@pytest.mark.parametrize("q,p", CASES.values())
def test_sine_reference_time_mesh_and_domain_sensitivity(q, p):
    changes = reference_refinement_v308(q, p)
    assert len(changes) == 4
    assert all(0 <= value < 1e-8 for value in changes.values())


def test_reference_campaign():
    evidence = run()
    assert len(evidence["gates"]) == 18 and evidence["passed"]
    assert not any(evidence[k] for k in ("continuum_certified", "dataset_certified", "training_eligible"))
