"""Explain a change of physical error ordering on one common quadrature."""
import numpy as np

from .molecular_midpoint_v302 import _state_from_payload
from .v308_basis import GRID
from .v308_reference import COMMON, REFERENCE_STEPS, Grid, fd, norm, sine_split
from .v308_spatial import physical_field_v308
from .v317_seed import CASES, FIRST, SEED, SHAPES


def squared_contrast_v317(a, b, reference, h):
    """Positive means a has the larger squared error. Use the difference of states."""
    return float(h*np.vdot((a-reference)+(b-reference), a-b).real)


def reference_contrast_v317(case, lookup, endpoints, n):
    """Separate changing the field at common nodes from changing quadrature and domain."""
    w, c = SHAPES[case]
    r = fd(GRID, *CASES[case], width=w, chirp=c)
    s = sine_split(COMMON, *CASES[case], REFERENCE_STEPS, width=w, chirp=c)
    indices = np.searchsorted(COMMON.x, GRID.x)
    if np.any(indices == len(COMMON.x)) or not np.array_equal(COMMON.x[indices], GRID.x):
        raise ValueError("finite-difference nodes are not nested in the sine grid")
    u, v = (_state_from_payload(lookup[case, "fixed", k, n]["arms"]["parent"]["state"])
            for k in (SEED, FIRST))
    a, b = (physical_field_v308(state, GRID.x, None) for state in (u, v))
    full_a, full_b = (physical_field_v308(state, COMMON.x, None) for state in (u, v))
    grid = squared_contrast_v317(a, b, r, GRID.h)
    sampled = squared_contrast_v317(a, b, s[indices], GRID.h)
    full = squared_contrast_v317(full_a, full_b, s, COMMON.h)
    shift = float(2*GRID.h*np.vdot(r-s[indices], a-b).real)
    row = endpoints[f"fixed-{n}"]
    residuals = [abs(sampled-grid-shift)]
    for name, value in (("grid_error", grid), ("sine_error", full)):
        reported = row[SEED]["parent"][name]**2 - row[FIRST]["parent"][name]**2
        residuals.append(abs(reported-value))
    return dict(grid=grid, sampled_sine=sampled, sine=full, reference_shift=shift,
                quadrature_and_domain_shift=full-sampled, closure=max(residuals),
                reference_distance=norm(r-s[indices], GRID.h))


def refinement_v317(case, lookup, n):
    """Post hoc FD reference refinement, keeping both Gaussian solutions fixed."""
    width, chirp = SHAPES[case]
    states = {k: _state_from_payload(lookup[case, "fixed", k, n]["arms"]["parent"]["state"])
              for k in (SEED, FIRST)}
    tests = []
    for divisor in (1, 2, 4, 8):
        grid = Grid(GRID.L, GRID.h/divisor)
        reference = fd(grid, *CASES[case], width=width, chirp=chirp)
        errors = {k: norm(physical_field_v308(v, grid.x, None)-reference, grid.h)
                  for k, v in states.items()}
        tests.append(dict(nodes=len(grid.x), h=grid.h, errors=errors,
                          difference=errors[SEED]-errors[FIRST]))
    return tests
