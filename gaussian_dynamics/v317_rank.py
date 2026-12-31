"""Audit the first dormant child's trial metric in native and common coordinates."""
from dataclasses import replace
from functools import cache

import numpy as np

from .curved_basis_adaptation_v293 import active_parameter_indices_v293
from .molecular_hamiltonian_v301 import build_molecular_tdvp_snapshot_v301
from .molecular_midpoint_v302 import _state_from_payload
from .v308_spatial import FRAMES
from .v309_moving import CFG, _model
from .v310_matched import COUNT
from .v312_clock import FORK, TIMES

_MASK = [True] + [False]*(COUNT-1)
_TRIAL = [True, True] + [False]*(COUNT-2)
_DIMENSION = 8*COUNT+8
_UNMEASURED = ("projected_shape_rank", "projected_shape_condition", "projected_shape_cutoff",
               "projected_shape_metric_spectrum", "shape_velocity_amplification", "base_shape_speed",
               "trial_shape_speed", "trial_metric_rank", "trial_svd_residual")


@cache
def _bridge(frame):
    # The stationary operator depends only on the frame. Each call below
    # reconstructs the state and both tangent matrices afresh.
    return _model("central", frame)[1]


def _measure(state, bridge):
    """Rebuild the full metric and separately project the four new shape columns."""
    base, trial = (build_molecular_tdvp_snapshot_v301(
        state, bridge, bridge.grid, active_shape_mask=mask).snapshot for mask in (_MASK, _TRIAL))
    if base.solve_receipt.rank != _DIMENSION-4 or trial.metric.shape != (_DIMENSION, _DIMENSION):
        raise ValueError("invalid active dimension at fork")
    old, new = (active_parameter_indices_v293(state, mask) for mask in (_MASK, _TRIAL))
    child = trial.jacobian[:, ~np.isin(new, old)]
    j = np.vstack((base.jacobian.real, base.jacobian.imag))
    k = np.vstack((child.real, child.imag))
    u, s, _ = np.linalg.svd(j, full_matrices=False)
    keep = s**2 > max(CFG.tangent_absolute_cutoff, CFG.tangent_relative_cutoff*s[0]**2)
    novel = k - u[:, keep] @ (u[:, keep].T @ k)
    spectrum = np.linalg.svd(novel, compute_uv=False)**2
    cutoff = max(CFG.tangent_absolute_cutoff, CFG.tangent_relative_cutoff*float(spectrum[0]))
    projected = int(np.count_nonzero(spectrum > cutoff))
    return trial.solve_receipt, projected, cutoff, spectrum


def rank_audit_v317(row):
    """Check the recorded rejection without changing a live mask or SVD threshold.

    Native singular values are coordinate dependent. The common calculation
    applies the fixed-frame parameterization to exactly the same physical state.
    A population veto precedes any attempt to solve the larger system.
    """
    threshold = CFG.inherited.newborn_activation_population
    out = dict(ok=False, reported_rank=None, native_rank=None, common_rank=None,
               native_tail=None, common_tail=None, native_cutoff=None, common_cutoff=None,
               population=None, threshold=threshold)
    try:
        frame, proposal = row["frame"], row["activation"]
        out["reported_rank"] = proposal["trial_metric_rank"]
        state = _state_from_payload(row["fork"]).validate(require_normalized=False)
        if (frame not in FRAMES or state.time_au != TIMES[FORK]
                or (state.ngaussian, state.ndim, state.nstate) != (COUNT, 1, 4)
                or row["masks"][-1] != _MASK or proposal["activated"] is not False
                or proposal["packet_id"] != "g000001" or type(proposal["packet_index"]) is not int
                or proposal["packet_index"] != 1):
            return out
        child = state.coefficients[1]
        population = out["population"] = float(np.vdot(child, child).real)
        measured = proposal["coefficient_norm_squared"]
        if (type(measured) not in (float, int) or measured < 0
                or (measured < threshold) != (population < threshold)
                or not np.isclose(measured, population, atol=1e-15, rtol=1e-10)):
            return out
        if population < threshold:
            out["ok"] = (proposal["reason"] == "insufficient_coefficient_population"
                         and all(proposal[k] is None for k in _UNMEASURED))
            return out

        bridge = _bridge(frame)
        if row["operator"] != bridge.grid.fingerprint:
            return out
        native, projected, cutoff, reconstructed = _measure(state, bridge)
        if frame == "moving":
            coefficients = np.array([bridge.gauge.matrix(q) @ c
                                     for q, c in zip(state.q, state.coefficients, strict=True)])
            fixed = replace(state, coefficients=coefficients)
            common, common_projected, _, _ = _measure(fixed, _bridge("fixed"))
        else:
            common, common_projected = native, projected
        out.update(native_rank=native.rank, common_rank=common.rank,
                   native_cutoff=native.cutoff, common_cutoff=common.cutoff,
                   native_tail=native.singular_values[-4:].tolist(),
                   common_tail=common.singular_values[-4:].tolist())
        spectrum = np.asarray(proposal["projected_shape_metric_spectrum"], float)
        out["ok"] = bool(
            type(out["reported_rank"]) is int and out["reported_rank"] == native.rank
            and 0 < native.rank < _DIMENSION and 0 < common.rank < _DIMENSION
            and type(proposal["projected_shape_rank"]) is int
            and proposal["projected_shape_rank"] == projected == common_projected == 4
            and proposal["projected_shape_cutoff"] == cutoff
            and spectrum.shape == (4,) and np.all(np.isfinite(spectrum))
            and np.all(np.diff(spectrum) <= 0) and np.all(spectrum > cutoff)
            and np.allclose(spectrum, reconstructed, rtol=1e-7, atol=0.)
            and proposal["projected_shape_condition"] == spectrum[0]/spectrum[-1]
            and proposal["reason"] == "incomplete_active_metric")
    except (KeyError, TypeError, IndexError, AttributeError, ValueError, OverflowError, np.linalg.LinAlgError):
        return out
    return out
