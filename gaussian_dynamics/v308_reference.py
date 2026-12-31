"""Independent fixed-frame oracles for the v0.30.7 singlet/triplet fixture.

Atomic units. Both operators use the same Dirichlet walls and the same sampled
continuum wavepacket. No grid renormalization or phase alignment is applied.
"""
from dataclasses import dataclass
from itertools import pairwise
import platform

import numpy as np
import scipy
from scipy.fft import dst, idst
from scipy.sparse import block_diag, csr_matrix, diags, eye, kron
from scipy.sparse.linalg import expm_multiply

BASE_COMMIT = "4941362409b2417f56a726588f88c797ea1b2a7d"
CASES = {"central": (.1, .3), "displaced": (-.25, .55)}
T = .08
MASS = 2.


@dataclass(frozen=True)
class Grid:
    """Interior points -L+h, ..., L-h. The v0.30.7 grid has L=3.5, h=0.5."""
    L: float
    h: float

    def __post_init__(self):
        if not np.isfinite(self.L) or not np.isfinite(self.h) or self.L <= 0 or self.h <= 0:
            raise ValueError("L and h must be finite and positive")
        n = round(2*self.L/self.h)
        if n < 2 or not np.isclose(n*self.h, 2*self.L, rtol=0, atol=1e-12):
            raise ValueError("grid must fit exact Dirichlet boundaries")

    @property
    def x(self):
        return -self.L + self.h*np.arange(1, round(2*self.L/self.h))


COMMON = Grid(9., .03125)
REFERENCE_STEPS = 160


def potential(x, soc=True):
    """Explicit electronic blocks in (S, T-1, T0, T+1) order."""
    x = np.asarray(x, float)
    if x.ndim != 1 or not np.all(np.isfinite(x)) or not isinstance(soc, (bool, np.bool_)):
        raise ValueError("expected finite nodes and a Boolean SOC flag")
    v = np.zeros((x.size, 4, 4), complex)
    v[:, 0, 0] = .5*.012*(x+.55)**2
    v[:, 1, 1] = v[:, 2, 2] = v[:, 3, 3] = .5*.010*(x-.55)**2 + .004
    if soc:
        lam = .2*(.75+.10*x + 1j*(-.28+.06*x))
        mu = .2*(.42-.04*x)
        v[:, 0, 1:] = np.stack((lam, 1j*mu, lam.conj()), axis=1)
        v[:, 1:, 0] = v[:, 0, 1:].conj()
    return v


def _shape_kwargs(shapes, case):
    """Look up the prescribed launch independently of the propagated packets."""
    if shapes is None:
        return {}
    if case not in shapes:
        raise ValueError(f"missing reference shape for {case}")
    width, chirp = shapes[case]
    return dict(width=width, chirp=chirp)


def initial(x, q, p, *, width=1.1, chirp=.08):
    """Sample a continuum-normalized singlet with density variance 1/(2*width)."""
    if (any(isinstance(a, bool) or not isinstance(a, (int, float, np.integer, np.floating))
            or not np.isfinite(a) for a in (width, chirp)) or width <= 0):
        raise ValueError("expected a finite positive width and finite real chirp")
    z = np.asarray(x, float) - q
    if z.ndim != 1 or not np.all(np.isfinite(z)) or not np.isfinite(p):
        raise ValueError("expected finite initial conditions and nodes")
    field = np.zeros((len(z), 4), complex)
    field[:, 0] = (width/np.pi)**.25 * np.exp(-.5*(width-1j*chirp)*z*z + 1j*p*z)
    return field


def hamiltonian(grid, soc=True):
    """Construct the three-point stencil independently of molecular link transport."""
    x = grid.x
    k = diags([-1., 2., -1.], [-1, 0, 1], shape=(len(x), len(x))) / (2*MASS*grid.h**2)
    return kron(k, eye(4), format="csr") + block_diag([csr_matrix(v) for v in potential(x, soc)], format="csr")


def norm(f, h):
    return float(np.sqrt(h*np.sum(np.abs(f)**2)))


def triplet(f, h):
    total = norm(f, h)
    if not np.isfinite(total) or total <= 0 or np.ndim(f) != 2 or np.shape(f)[1] != 4:
        raise ValueError("triplet population requires a finite, nonzero four-state field")
    return float(h*np.sum(np.abs(np.asarray(f)[:, 1:])**2)/total**2)


def fd(grid, q, p, soc=True, *, width=1.1, chirp=.08):
    """Exponential propagation of the complete finite-difference operator."""
    psi = initial(grid.x, q, p, width=width, chirp=chirp)
    return expm_multiply(-1j*T*hamiltonian(grid, soc), psi.ravel()).reshape(-1, 4)


def sine_split(grid, q, p, steps, soc=True, *, width=1.1, chirp=.08):
    """Strang splitting with the spectral kinetic energy in the DST-I basis."""
    if isinstance(steps, bool) or not isinstance(steps, (int, np.integer)) or steps < 1:
        raise ValueError("positive integer steps required")
    x, dt = grid.x, T/steps
    energies, u = np.linalg.eigh(potential(x, soc))
    half = (u * np.exp(-.5j*dt*energies)[:, None, :]) @ u.conj().transpose(0, 2, 1)
    k = np.pi*np.arange(1, len(x)+1)/(2*grid.L)
    phase = np.exp(-1j*dt*k*k/(2*MASS))[:, None]
    f = initial(x, q, p, width=width, chirp=chirp)
    for _ in range(steps):
        f = np.einsum("nij,nj->ni", half, f)
        f = idst(phase * dst(f, type=1, axis=0, norm="ortho"), type=1, axis=0, norm="ortho")
        f = np.einsum("nij,nj->ni", half, f)
    return f


def indices(small, large):
    ids = np.rint((small.x+large.L)/large.h).astype(int) - 1
    if (np.any(ids < 0) or np.any(ids >= len(large.x))
            or not np.allclose(large.x[ids], small.x, rtol=0, atol=1e-12)):
        raise ValueError("grids must have aligned nested nodes")
    return ids


def _field(grid, field):
    field = np.asarray(field)
    if field.shape != (len(grid.x), 4) or not np.all(np.isfinite(field)):
        raise ValueError("expected one finite four-state spinor per grid point")
    return field


def spatial_difference(coarse, a, fine, b):
    """Restrict to shared nodes at fixed walls, using coarse quadrature."""
    if coarse.L != fine.L or fine.h >= coarse.h:
        raise ValueError("spatial refinement needs fixed boundaries and finer mesh")
    return norm(_field(coarse, a) - _field(fine, b)[indices(coarse, fine)], coarse.h)


def domain_difference(small, a, large, b):
    """Include the exterior tail by extending the smaller field by zero."""
    if small.h != large.h or small.L >= large.L:
        raise ValueError("domain refinement needs fixed spacing and larger domain")
    difference = _field(large, b).astype(complex)
    difference[indices(small, large)] -= _field(small, a)
    return norm(difference, large.h)


def order(a, b):
    return float(np.log2(a/b)) if a > 0 and b > 0 else None


def reference_refinement_v308(q, p):
    """Perturb each sine reference setting separately and then halve both h and dt."""
    fine = Grid(COMMON.L, COMMON.h/2)
    large = Grid(11., COMMON.h)
    ref = sine_split(COMMON, q, p, REFERENCE_STEPS)

    def compare(grid, steps):
        restricted = sine_split(grid, q, p, steps)[indices(COMMON, grid)]
        return norm(ref - restricted, COMMON.h)

    return {
        "reference_spatial_difference": compare(fine, REFERENCE_STEPS),
        "reference_temporal_difference": compare(COMMON, 2*REFERENCE_STEPS),
        "reference_domain_restricted_difference": compare(large, REFERENCE_STEPS),
        "reference_joint_refinement_difference": compare(fine, 2*REFERENCE_STEPS),
    }


def _reference_case(q, p):
    domains = [Grid(L, .0625) for L in (3.5, 5., 7., 9.)]
    meshes = [Grid(9., h) for h in (.5, .25, .125, .0625, .03125)]
    fields = {g: fd(g, q, p) for g in domains + meshes}
    de = [domain_difference(a, fields[a], b, fields[b]) for a, b in pairwise(domains)]
    se = [spatial_difference(a, fields[a], b, fields[b]) for a, b in pairwise(meshes)]
    steps = [10, 20, 40, 80]
    spec = [sine_split(COMMON, q, p, n) for n in steps]
    te = [norm(a-b, COMMON.h) for a, b in pairwise(spec)]
    cross = [norm(fields[g]-sine_split(g, q, p, steps[-1]), g.h) for g in meshes]
    drift = max(abs(norm(f, g.h)-norm(initial(g.x, q, p), g.h)) for g, f in fields.items())
    baseline = Grid(3.5, .5)
    restricted = spec[-1][indices(baseline, COMMON)]
    return {
        "q0": q, "p0": p, "domain_L": [g.L for g in domains], "domain_h": domains[0].h,
        "domain_differences": de, "spatial_L": COMMON.L, "spatial_h": [g.h for g in meshes],
        "spatial_differences": se, "spatial_orders": [order(a, b) for a, b in pairwise(se)],
        "sine_steps": steps, "sine_step_differences": te,
        "sine_orders": [order(a, b) for a, b in pairwise(te)],
        "fd_vs_sine_differences": cross, "max_fd_norm_drift": drift,
        "fine_fd_triplet_population": triplet(fields[COMMON], COMMON.h),
        "fine_sine_triplet_population": triplet(spec[-1], COMMON.h),
        "soc_off_triplet_population": triplet(fd(COMMON, q, p, False), COMMON.h),
        "v307_reference_restricted_difference": norm(fd(baseline, q, p)-restricted, baseline.h),
        "original_grid_initial_norm": norm(initial(baseline.x, q, p), baseline.h),
        "fine_grid_initial_norm": norm(initial(COMMON.x, q, p), COMMON.h),
    }


def run():
    """Run the Phase A reference probe independently of all Gaussian trajectories."""
    cases = {name: _reference_case(q, p) for name, (q, p) in CASES.items()}
    gates = {}
    for name, case in cases.items():
        de, cross = case["domain_differences"], case["fd_vs_sine_differences"]
        gates.update({
            f"{name}:domain_decreases": bool(np.all(np.diff(de) < 0)),
            f"{name}:finest_domain_difference_below_1e-7": de[-1] < 1e-7,
            f"{name}:second_order_spatial": all(o is not None and 1.8 < o < 2.2 for o in case["spatial_orders"]),
            f"{name}:sine_second_order_time": all(o is not None and 1.8 < o < 2.2 for o in case["sine_orders"]),
            f"{name}:cross_method_decreases": bool(np.all(np.diff(cross) < 0)),
            f"{name}:fine_cross_method_below_1e-4": cross[-1] < 1e-4,
            f"{name}:norm_drift_below_1e-10": case["max_fd_norm_drift"] < 1e-10,
            f"{name}:soc_off_zero": case["soc_off_triplet_population"] < 1e-20,
            f"{name}:nonzero_soc_transfer": case["fine_fd_triplet_population"] > 1e-5,
        })
    return {
        "schema": "gnd-v0308-reference-probe-v1", "baseline_commit": BASE_COMMIT,
        "runtime": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
        "scope": "analytic four-state reference only", "time_au": T, "mass_au": MASS,
        "cases": cases, "gates": gates, "passed": all(gates.values()),
        "continuum_certified": False, "dataset_certified": False, "training_eligible": False,
    }
