"""Native two-packet SOC refinement with fresh admission on every grid."""
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply

from .analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from .analytic_soc_bridge_v308 import PreparedSOCBridgeV308
from .curved_basis_adaptation_v293 import evaluate_curved_state_v293
from .molecular_admission_v305 import (
    evaluate_molecular_admission_v305, replay_molecular_admission_v305,
    serialize_molecular_admission_v305,
)
from .molecular_checkpoints_v307 import (
    run_molecular_checkpoints_v307, replay_checkpoint_trajectory_v307,
    serialize_checkpoint_trajectory_v307,
)
from .pre_ml_contract_v294 import stable_hash_v294
from .v307_benchmark import CHECKPOINTS_V307, _settings_v307
from .v308_reference import CASES, T, Grid, fd, norm

# Refine h at fixed walls, enlarge the box at h=1/8, then refine h again.
GRIDS = (Grid(3.5, .5), Grid(3.5, .25), Grid(3.5, .125), Grid(5., .125),
         Grid(7., .125), Grid(7., .0625), Grid(7., .03125))
LEVELS = tuple((grid, 80) for grid in GRIDS) + ((GRIDS[-1], 40),)
FRAMES = ("fixed", "moving")


def physical_field_v308(state, x, gauge):
    """Direct evaluation in the fixed spin frame using G(R)W(R<-q)=G(q)."""
    state.validate(require_normalized=False)
    x = np.asarray(x, float)
    if (state.ndim, state.nstate) != (1, 4) or x.ndim != 1 or not np.all(np.isfinite(x)):
        raise ValueError("expected finite 1D nodes and a four-state spinor")
    z = x[:, None] - state.q[:, 0]
    w, b = state.width_matrices[:, 0, 0], state.chirp_matrices[:, 0, 0]
    g = (w/np.pi)**.25 * np.exp(-.5*(w-1j*b)*z*z + 1j*state.p[:, 0]*z)
    c = state.coefficients
    if gauge is not None:
        c = np.array([gauge.matrix(q) @ v for q, v in zip(state.q, c)])
    return g @ c


def _fixed(values, points, gauge):
    if gauge is None:
        return values
    return np.array([gauge.matrix(x) @ v for x, v in zip(points, values)])


def _diagnostics(trace):
    steps = [p for r in trace for p in r.receipt["propagations"]]
    start = steps[0]["before_observables"]
    result = {"substep_count": len(steps)}
    for name in ("scaled_midpoint_residual", "midpoint_metric_condition",
                 "midpoint_svd_residual", "midpoint_null_rhs_relative"):
        result["max_" + name] = max(p[name] for p in steps)
    for name in ("norm", "energy_hartree"):
        result["max_" + name + "_drift"] = max(
            abs(p["after_observables"][name] - start[name]) for p in steps
        )
    return result


def spatial_run_v308(case, frame, level, *, trace_directory=None):
    """Use the original midpoint, activation and admission code throughout."""
    if frame not in FRAMES or case not in CASES or type(level) is not int or not 0 <= level < len(LEVELS):
        raise ValueError("invalid spatial campaign case, frame or level")
    mesh, n = LEVELS[level]
    q, p = CASES[case]
    state, _, _, gauge, config = analytic_soc_fixture_v307(q0=q, p0=p, moving=frame == "moving")
    bridge = PreparedSOCBridgeV308(config, gauge if frame == "moving" else None, mesh.x)
    grid = bridge.grid
    key = f"v308-{case}-{frame}-{level}"
    identity = dict(family_id="analytic-singlet-triplet", trajectory_id=key)
    settings = _settings_v307()
    admission = evaluate_molecular_admission_v305(state, bridge, grid, **identity, step=0, settings=settings)
    if admission.receipt["event_kind"] != "spawn":
        raise ValueError(f"{key}: two-packet study requires a native admission")
    selected = admission.receipt["selected_candidate_serial"]
    attempt = admission.receipt["candidate_decisions"][selected]["attempt"]
    birth = serialize_molecular_admission_v305(admission.receipt)
    trace = run_molecular_checkpoints_v307(
        admission.after, bridge, grid, checkpoint_times=CHECKPOINTS_V307, substeps=n,
        **identity, **admission.receipt["after_metadata"], basis_settings=settings,
    )
    serialized = serialize_checkpoint_trajectory_v307(trace)
    replayed = None
    if level == 0:
        verified = replay_molecular_admission_v305(birth, bridge, grid)
        rebuilt = replay_checkpoint_trajectory_v307(serialized, bridge, grid)
        replayed = verified.receipt == admission.receipt and serialize_checkpoint_trajectory_v307(rebuilt) == serialized
    if trace_directory is not None:
        directory = Path(trace_directory)
        directory.mkdir(parents=True, exist_ok=True)
        (directory / f"{key}.admission.json").write_text(birth)
        (directory / f"{key}.trace.json").write_text(serialized)

    quad = grid.quadrature
    connection = bridge.connection_field()
    psi = evaluate_curved_state_v293(state, connection, quad)
    exact = expm_multiply(-1j*T*grid.matrix, psi.ravel()).reshape(-1, 4)
    oracle = _fixed(exact, quad.points, bridge.gauge)
    result = trace[-1].after
    native = evaluate_curved_state_v293(result, connection, quad)
    direct = physical_field_v308(result, mesh.x, bridge.gauge)
    checkpoints = []
    for step in trace:
        r = step.receipt
        checkpoints.append(dict(
            time=r["checkpoint_time"], mask=r["after_metadata"]["active_shape_mask"],
            event=r["topology"]["event_kind"] if r["topology"] else None,
            status=r["topology_status"], after=r["after"],
            decisions=[trial["reason"] for trial in r["activation"]["trials"]],
        ))
    row = dict(
        case=case, frame=frame, level=level, half_domain=mesh.L, spacing=mesh.h, substeps=n,
        operator_fingerprint=grid.fingerprint, admission_fingerprint=admission.receipt["fingerprint"],
        trace_fingerprint=json.loads(serialized)["fingerprint"], replayed=replayed,
        birth=admission.receipt["event_kind"], admitted=admission.receipt["after_state"],
        selected=selected, projection_loss=attempt["projection"]["relative_loss"],
        energy_jump=attempt["energy_jump_hartree"],
        gains=[c["record"]["predicted_residual_reduction"]
               for c in admission.receipt["screening"]["candidates"]],
        initial_mask=admission.receipt["after_metadata"]["active_shape_mask"],
        checkpoints=checkpoints, diagnostics=_diagnostics(trace),
        operator_error=norm(oracle-fd(mesh, q, p), mesh.h),
        evaluator_error=norm(direct-_fixed(native, quad.points, bridge.gauge), mesh.h),
        grid_reference_error=norm(direct-oracle, mesh.h),
    )
    row["fingerprint"] = stable_hash_v294(row)
    return row
