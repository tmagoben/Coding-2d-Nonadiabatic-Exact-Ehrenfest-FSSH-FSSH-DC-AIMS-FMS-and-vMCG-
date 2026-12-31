"""The two numerical oracles must start with the prescribed packet shape."""
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from gaussian_dynamics.v308_reference import (COMMON, MASS, T, Grid, fd, hamiltonian, initial,
                                               norm, potential, sine_split)
from gaussian_dynamics.v309_moving import _model
from gaussian_dynamics.v310_benchmark import _audit_pairs
from gaussian_dynamics.v314_benchmark import _refined_sine
from gaussian_dynamics.v316_first import FIRST
from gaussian_dynamics.v316_receipts import first_history_v316


def test_width_controls_density_and_chirp_controls_phase():
    q, p, width, chirp = -.35, -.75, .9, -.25
    z = COMMON.x - q
    psi = initial(COMMON.x, q, p, width=width, chirp=chirp)
    assert not np.any(psi[:, 1:])
    assert norm(psi, COMMON.h) == pytest.approx(1., abs=1e-14, rel=0)
    variance = COMMON.h * np.sum(z**2 * abs(psi[:, 0])**2)
    assert variance == pytest.approx(1/(2*width), abs=1e-14, rel=0)
    unphased = psi[:, 0] * np.exp(-1j*(p*z + chirp*z**2/2))
    np.testing.assert_allclose(unphased, (width/np.pi)**.25 * np.exp(-width*z**2/2),
                               rtol=0, atol=1e-15)


@pytest.mark.parametrize("frame", ["fixed", "moving"])
def test_native_launch_matches_sampled_shape_in_physical_frame(frame):
    q, p = -.35, .75
    for width, chirp in ((.9, .08), (1.1, -.25)):
        state, bridge = _model("trial", frame, cases={"trial": (q, p)}, shape=(width, chirp))
        grid = bridge.grid
        _, local, _ = bridge.prepared_tdvp_inputs(state, grid, [True])
        expected = initial(grid.axes[0], q, p, width=width, chirp=chirp)
        if frame == "moving":
            local = np.array([bridge.gauge.matrix(x) @ v for x, v in zip(grid.quadrature.points, local)])
        np.testing.assert_allclose(local, expected, rtol=0, atol=1e-14)


@pytest.mark.parametrize("parameter,value", [
    ("width", 0.), ("width", -.5), ("width", np.inf), ("width", np.nan), ("width", True),
    ("chirp", .3j), ("chirp", np.nan), ("chirp", np.inf), ("chirp", False),
])
def test_invalid_shape_fails_closed(parameter, value):
    with pytest.raises(ValueError):
        initial(COMMON.x, .1, .3, **{parameter: value})


def test_changed_shape_is_propagated_by_both_operators():
    grid = Grid(3.5, .5)
    q, p = .15, -.65
    shape = dict(width=.93, chirp=-.21)
    psi = initial(grid.x, q, p, **shape)
    dense = expm(-1j*T*hamiltonian(grid).toarray()) @ psi.ravel()
    np.testing.assert_allclose(fd(grid, q, p, **shape).ravel(), dense, rtol=0, atol=2e-14)

    # One Strang step with the explicit orthonormal sine matrix.
    n = len(grid.x) + 1
    j = np.arange(1, n)
    s = np.sqrt(2/n) * np.sin(np.pi*np.outer(j, j)/n)
    phase = np.exp(-1j*T*(np.pi*j/(2*grid.L))**2/(2*MASS))
    half = expm(-.5j*T*potential(grid.x))
    field = np.einsum("nij,nj->ni", half, psi)
    field = s @ (phase[:, None]*(s.T @ field))
    expected = np.einsum("nij,nj->ni", half, field)
    np.testing.assert_allclose(sine_split(grid, q, p, 1, **shape), expected, rtol=0, atol=2e-14)


def test_mismatched_reference_shape_detected_on_primary_and_refined_grids():
    path = Path(__file__).resolve().parents[1] / "results/v0316_first_evidence.json"
    rows = [r for r in json.loads(path.read_text())["rows"] if r["case"] == "central"]
    jobs = [(r["case"], r["frame"], r["timing"], r["substeps"]) for r in rows]
    lookup = dict(zip(jobs, rows, strict=True))
    cases = {"central": (.1, .3)}
    plans = {FIRST: None}

    def compare(shapes):
        data, gates = _audit_pairs(rows, jobs, plans, arms=("parent",), cases=cases, shapes=shapes,
                                   history_check=lambda group, _: all(map(first_history_v316, group)))
        result = data["central"]
        extra = _refined_sine("central", lookup, result, cases=cases, plans=plans, shapes=shapes)
        endpoint = result["endpoints"]["fixed-20"][FIRST]["parent"]
        return gates, [endpoint["grid_error"], endpoint["sine_error"], *(x["errors"][FIRST] for x in extra)]

    gates, errors = compare(None)
    assert all(gates.values()) and max(errors) < 5e-4
    assert compare({"central": (1.1, .08)}) == (gates, errors)
    for wrong in ((.9, .08), (1.1, -.25)):
        gates, errors = compare({"central": wrong})
        assert not gates[f"central/{FIRST}/parent:references"] and min(errors) > .01
    with pytest.raises(ValueError, match="missing reference shape"):
        compare({})
