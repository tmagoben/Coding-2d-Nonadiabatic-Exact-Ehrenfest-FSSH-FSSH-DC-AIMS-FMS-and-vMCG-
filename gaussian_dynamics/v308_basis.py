"""Prospective fixed-geometry SOC basis study for v0.30.8.

Choose whole Gaussian spinor blocks using only H psi(0). Compare nested
Galerkin propagations with a separate grid exponential after selection.
Single-removal diagnostics leave the propagated endpoint unchanged.
"""
from dataclasses import replace

import numpy as np
from scipy.linalg import expm
from scipy.sparse import eye

from .analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from .correlated_basis_adaptation_v270 import (
    ControlledMultidimensionalBasisSettingsV270, generate_multidimensional_spawn_candidates_v270,
)
from .curved_basis_adaptation_v293 import coefficient_basis_v293
from .molecular_hamiltonian_v301 import build_molecular_grid_hamiltonian_v301
from .v308_reference import CASES, T, Grid, fd, norm, triplet


BUDGETS = (1, 2, 4, 8)
GRID = Grid(7., .125)
SCALES = (1., 2., 3.)
MAX_CONDITION = 1e6  # weighted basis, not its Gram matrix
STATE_LOSS = ControlledMultidimensionalBasisSettingsV270().maximum_projection_loss
ACTION_ERROR = .01  # diagnostic, calibrated on this fixture
ENERGY_SHIFT = 10.


def _dictionary(state):
    """Parent plus ±q and ±p displacements in parent width units."""
    candidates = []
    for scale in SCALES:
        settings = ControlledMultidimensionalBasisSettingsV270(
            position_displacement_in_width_units=scale, momentum_displacement_in_width_units=scale,
        )
        candidates.extend(generate_multidimensional_spawn_candidates_v270(state, settings=settings))
    return replace(
        state,
        q=np.vstack([state.q, *[c.q for c in candidates]]),
        p=np.vstack([state.p, *[c.p for c in candidates]]),
        width_matrices=np.repeat(state.width_matrices, len(candidates)+1, axis=0),
        chirp_matrices=np.repeat(state.chirp_matrices, len(candidates)+1, axis=0),
        coefficients=np.pad(state.coefficients, ((0, len(candidates)), (0, 0))),
    )


def _nested_spaces(blocks, action, budget):
    """Minimize ||(I - Q Q†) H psi|| over additions, in weighted coordinates."""
    if (blocks.ndim != 3 or blocks.shape[2] != 4 or action.shape != (blocks.shape[1],)
            or not np.all(np.isfinite(blocks)) or not np.all(np.isfinite(action))):
        raise ValueError("expected finite four-column spinor blocks and matching Hamiltonian action")
    selected = []
    for count in range(1, budget + 1):
        best = None
        for i in range(len(blocks) if selected else 1):  # mandatory parent
            if i in selected:
                continue
            basis = np.hstack([blocks[j] for j in [*selected, i]])
            q, s, _ = np.linalg.svd(basis, full_matrices=False)
            if len(s) < basis.shape[1] or s[-1] <= max(1e-12, s[0] / MAX_CONDITION):
                continue
            defect = float(np.linalg.norm(action - q @ (q.conj().T @ action)))
            # Resolve roundoff ties in the deterministic dictionary order.
            if best is None or defect < best[0] - 1e-13:
                best = defect, i, q, float(s[0] / s[-1])
        if best is None:
            raise ValueError("no full-rank, well-conditioned extension")
        defect, winner, q, condition = best
        selected.append(winner)
        yield q, dict(packets=count, selected=winner, rank=q.shape[1],
                      condition=condition, initial_defect=defect)


def _removals(blocks, selected, final, hamiltonian):
    """Independent leave-one-out trials. Block zero is the protected parent."""
    def space(ids):
        basis = np.hstack(blocks[ids])
        u, s, vh = np.linalg.svd(basis, full_matrices=False)
        if len(s) < basis.shape[1] or s[-1] <= max(1e-12, s[0] / MAX_CONDITION):
            raise ValueError("ill-conditioned pruning dictionary")
        return u, s, vh

    q, s, vh = space(selected)
    coeff = (vh.conj().T @ ((q.conj().T @ final) / s)).reshape(-1, 4)
    norm2 = np.vdot(final, final).real
    energy = np.vdot(final, hamiltonian @ final).real / norm2

    def action(u, field):
        # Both projections use the original endpoint's energy origin.
        return u @ (u.conj().T @ (hamiltonian @ field - energy*field))

    baseline = action(q, final)
    scale = np.linalg.norm(baseline)
    if not np.isfinite(scale) or scale <= 1e-12:
        raise ValueError("relative centered action error is undefined")
    trials = []
    for j, index in enumerate(selected[1:], 1):
        u, _, _ = space(selected[:j] + selected[j+1:])
        field = u @ (u.conj().T @ final)
        loss = float(np.linalg.norm(field-final)**2 / norm2)
        error = float(np.linalg.norm(action(u, field)-baseline) / scale)
        trials.append(dict(removed=index, coefficient_norm_squared=float(np.linalg.norm(coeff[j])**2),
                           state_loss=loss, action_error=error))
    eligible = [r for r in trials if r["state_loss"] <= STATE_LOSS]
    return dict(trials=trials, state_only=[r["removed"] for r in eligible],
                dual_budget=[r["removed"] for r in eligible if r["action_error"] <= ACTION_ERROR])


def _removal_difference(a, b):
    for key in ("state_only", "dual_budget"):
        if a[key] != b[key]:
            raise ValueError("inconsistent removal decisions")
    return max(abs(x[k]-y[k]) for x, y in zip(a["trials"], b["trials"], strict=True)
               for k in ("removed", "coefficient_norm_squared", "state_loss", "action_error"))


def _trajectory(case, moving):
    q0, p0 = CASES[case]
    state, bridge, _, _, _ = analytic_soc_fixture_v307(q0=q0, p0=p0, moving=moving)
    grid = build_molecular_grid_hamiltonian_v301(bridge, (GRID.x,))
    dictionary = _dictionary(state)
    phi = coefficient_basis_v293(dictionary, bridge.connection_field(), grid.quadrature)
    blocks = np.sqrt(GRID.h) * np.moveaxis(phi, 2, 0).reshape(dictionary.ngaussian, -1, 4)
    psi = blocks[0] @ state.coefficients[0]
    action = grid.matrix @ psi
    spaces = list(_nested_spaces(blocks, action, max(BUDGETS)))
    steps, endpoints = [], {}
    for q, row in spaces:
        index = row["selected"]
        row.update(q=float(dictionary.q[index, 0]), p=float(dictionary.p[index, 0]))
        steps.append(row)
        if row["packets"] not in BUDGETS:
            continue
        reduced = q.conj().T @ (grid.matrix @ q)
        final = q @ (expm(-1j*T*reduced) @ (q.conj().T @ psi))
        field = final.reshape(-1, 4) / np.sqrt(GRID.h)
        if moving:
            field = np.array([bridge.gauge.matrix(x) @ v for x, v in zip(grid.quadrature.points, field)])
        endpoints[row["packets"]] = field
        row.update(
            triplet_population=triplet(field, GRID.h),
            norm_squared_drift=float(abs(np.vdot(final, final) - np.vdot(psi, psi))),
            energy_drift=float(abs(np.vdot(final, grid.matrix @ final)/np.vdot(final, final)
                                   - np.vdot(psi, action)/np.vdot(psi, psi))),
        )
        if row["packets"] == max(BUDGETS):
            selected = [r["selected"] for r in steps]
            row["pruning"] = _removals(blocks, selected, final, grid.matrix)
            shifted = grid.matrix + ENERGY_SHIFT * eye(grid.matrix.shape[0])
            row["pruning"]["energy_shift_difference"] = _removal_difference(
                row["pruning"], _removals(blocks, selected, final, shifted))
    return steps, endpoints


def run_basis_study_v308():
    """Record empirical budget trends, including any nonmonotone endpoint errors."""
    cases, gates = {}, {}
    for case in CASES:
        fixed, a = _trajectory(case, False)
        moving, b = _trajectory(case, True)
        # Keep the future oracle entirely outside both selection and propagation.
        reference = fd(GRID, *CASES[case])
        for path, fields in ((fixed, a), (moving, b)):
            for n in BUDGETS:
                path[n-1]["reference_error"] = norm(fields[n]-reference, GRID.h)
        differences = [norm(a[n]-b[n], GRID.h) for n in BUDGETS]
        population = triplet(reference, GRID.h)
        cases[case] = dict(fixed=fixed, moving=moving, gauge_differences=differences,
                           reference_triplet_population=population)
        rows = fixed + moving
        measured = [r for r in rows if r["packets"] in BUDGETS]
        trials = [path[-1]["pruning"] for path in (fixed, moving)]
        cases[case]["pruning_gauge_difference"] = _removal_difference(*trials)
        gates.update({
            f"{case}:complete_spinor_blocks": all(
                r["rank"] == 4*r["packets"] and r["condition"] < MAX_CONDITION for r in rows),
            f"{case}:decreasing_defect": all(
                np.all(np.diff([r["initial_defect"] for r in path]) < 0) for path in (fixed, moving)),
            f"{case}:same_selection": all(x["selected"] == y["selected"] for x, y in zip(fixed, moving)),
            f"{case}:physical_gauge": max(differences) < 1e-10,
            f"{case}:pruning_invariance": cases[case]["pruning_gauge_difference"] < 1e-10
                and all(r["energy_shift_difference"] < 1e-10 for r in trials),
            f"{case}:action_veto": all(len(r["dual_budget"]) < len(r["state_only"]) for r in trials),
            f"{case}:conservation": all(
                r["norm_squared_drift"] < 1e-11 and r["energy_drift"] < 1e-11 for r in measured),
            f"{case}:endpoint_improvement": all(
                path[-1]["reference_error"] < min(5e-4, path[0]["reference_error"])
                and abs(path[-1]["triplet_population"] - population) < 1e-7 for path in (fixed, moving)),
        })
    return dict(schema="gnd-fixed-geometry-soc-budget-v0.30.8-dev", time_au=T,
                half_domain=GRID.L, spacing=GRID.h, budgets=list(BUDGETS),
                diagnostic_pruning=dict(max_relative_squared_state_loss=STATE_LOSS,
                                        max_relative_centered_action_error=ACTION_ERROR,
                                        energy_shift_hartree=ENERGY_SHIFT, protected_parent=0),
                displacement_scales=list(SCALES), cases=cases, gates=gates, passed=all(gates.values()),
                continuum_certified=False, dataset_certified=False, training_eligible=False)
