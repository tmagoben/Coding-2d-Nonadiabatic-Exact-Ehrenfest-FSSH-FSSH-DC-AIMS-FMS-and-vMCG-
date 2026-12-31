"""Repeated births and paired removal continuations on the analytic SOC grid.

Unlike the serial v307 policy this experiment permits concurrent dormant packets.
Their coefficients always move. Only admitted shape columns enter the Jacobian.
"""
from dataclasses import replace

import numpy as np

from .analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from .analytic_soc_bridge_v308 import PreparedSOCBridgeV308
from .correlated_basis_adaptation_v270 import generate_multidimensional_spawn_candidates_v270
from .curved_basis_adaptation_v292 import CurvedBasisSettingsV292, _evaluate_complete_coefficient_tangent_v292
from .curved_basis_adaptation_v293 import TDVPMetricErrorV293
from .molecular_active_v306 import activate_molecular_shapes_v306, molecular_active_midpoint_step_v306
from .molecular_hamiltonian_v301 import build_molecular_tdvp_snapshot_v301
from .molecular_midpoint_v302 import MolecularMidpointSettingsV302, _observables, _state_payload
from .molecular_pruning_v309 import prune_molecular_packet_v309
from .pre_ml_contract_v294 import stable_hash_v294
from .v308_basis import GRID, SCALES, MAX_CONDITION
from .v308_reference import CASES
from .v308_spatial import FRAMES

TIMES = tuple(i/200 for i in range(17))
FORK = 14  # t = .070, followed by two more physical intervals
POLICIES = ("two", "early", "delayed")
BIRTH_LIMIT = 5e9  # headroom relative to the 1e10 metric cutoff
CFG = CurvedBasisSettingsV292()


def _model(case, frame, *, cases=CASES, shape=None):
    q, p = cases[case]
    moving = frame == "moving"
    state, _, _, gauge, config = analytic_soc_fixture_v307(q0=q, p0=p, moving=moving)
    if shape is not None:
        width, chirp = shape
        if (any(isinstance(v, bool) or not isinstance(v, (int, float, np.integer, np.floating))
                or not np.isfinite(v) for v in shape) or width <= 0):
            raise ValueError("invalid initial Gaussian shape")
        state = replace(state, width_matrices=np.array([[[width]]]),
                        chirp_matrices=np.array([[[chirp]]]))
    return state, PreparedSOCBridgeV308(config, gauge if moving else None, GRID.x)


def _dictionary(state, used):
    """Twelve slots relative to the current parent, consumed at most once."""
    for scale in SCALES:
        config = replace(CFG.inherited, position_displacement_in_width_units=scale,
                         momentum_displacement_in_width_units=scale)
        for c in generate_multidimensional_spawn_candidates_v270(state, settings=config):
            if c.source_packet != 0:
                continue
            slot = f"{c.displacement_kind}:{c.sign * scale:+g}"
            if slot not in used:
                yield slot, c


def _append(state, child):
    # The old basis is nested. Its exact inclusion has no projection roundoff.
    return replace(state, q=np.vstack([state.q, child.q]), p=np.vstack([state.p, child.p]),
                   width_matrices=np.concatenate([state.width_matrices, child.width_matrices[None]]),
                   chirp_matrices=np.concatenate([state.chirp_matrices, child.chirp_matrices[None]]),
                   coefficients=np.pad(state.coefficients, ((0, 1), (0, 0))))


def _grow(state, bridge, mask, used, *, required_slot=None, select=None):
    """Rank whole, unseeded spinor blocks against the current active tangent."""
    grid = bridge.grid
    base = build_molecular_tdvp_snapshot_v301(state, bridge, grid, active_shape_mask=mask)
    if base.snapshot.solve_receipt.rank != len(base.snapshot.velocity):
        raise TDVPMetricErrorV293("rank loss before birth")
    obs = _observables(base, grid.quadrature)
    old_defect = np.linalg.norm(base.snapshot.residual_weighted)**2
    trials, choices = [], []
    for slot, child in _dictionary(state, used):
        trial = _append(state, child)
        row = dict(slot=slot, reason="metric_rejected")
        trials.append(row)
        try:
            ev = build_molecular_tdvp_snapshot_v301(trial, bridge, grid, active_shape_mask=[*mask, False])
        except TDVPMetricErrorV293:
            continue
        snap = ev.snapshot
        solve = snap.solve_receipt
        row.update(rank=solve.rank, dimension=len(snap.velocity), condition=solve.condition_number)
        if solve.rank != len(snap.velocity) or solve.condition_number > BIRTH_LIMIT:
            continue
        # The first 4N columns differentiate real coefficients, in packet order.
        k = snap.jacobian[:, :4*trial.ngaussian]
        basis_condition = float(np.linalg.cond(k))
        if not np.isfinite(basis_condition) or basis_condition >= MAX_CONDITION:
            row["reason"] = "basis_rejected"
            continue
        score = _evaluate_complete_coefficient_tangent_v292(base.snapshot, child, k[:, -4:], settings=CFG)
        gain = score.predicted_residual_reduction
        measured = float(old_defect - np.linalg.norm(snap.residual_weighted)**2)
        row.update(reason="residual_rejected", basis_condition=basis_condition, block_rank=score.schur_rank,
                   predicted_gain=gain, measured_gain=measured)
        if not score.admitted or score.schur_rank != 8:
            continue
        if not np.isclose(measured, gain, atol=1e-14, rtol=1e-5):
            raise ValueError("projected gain disagrees with the enlarged active solve")
        new_obs = _observables(ev, grid.quadrature)
        delta = new_obs["energy_hartree"] - obs["energy_hartree"]
        loss = float(np.sum(grid.quadrature.weights[:, None]*abs(ev.psi-base.psi)**2)/obs["norm"])
        if loss > 1e-24 or abs(delta) > 1e-12:
            raise ValueError("zero-coefficient embedding changed the physical state")
        row.update(reason="not_selected", state_loss=loss, energy_jump_hartree=delta)
        choices.append((trial, row))
    if required_slot is not None:
        # Matched experiments prescribe the displacement, never its admissibility.
        choices = [pair for pair in choices if pair[1]["slot"] == required_slot]
    if not choices:
        return state, dict(selected=None, trials=trials)
    if select is None:
        best = max(row["predicted_gain"] for _, row in choices)
        winner, row = next(pair for pair in choices if pair[1]["predicted_gain"] >= best-1e-14)
    else:
        # The selector may rank admitted blocks but cannot return an evolved state.
        slot = select(choices)
        (winner, row), = (pair for pair in choices if pair[1]["slot"] == slot)
    row["reason"] = "admitted"
    return winner, dict(selected=row["slot"], trials=trials)


def _interval(state, bridge, meta, end, substeps, *, midpoint=MolecularMidpointSettingsV302()):
    steps = []
    mask = meta["active_shape_mask"]
    for target in np.linspace(state.time_au, end, substeps+1)[1:]:
        result = molecular_active_midpoint_step_v306(
            state, bridge, bridge.grid, float(target-state.time_au),
            active_shape_mask=mask, require_full_rank=True, settings=midpoint,
        )
        steps.append(result.receipt)
        state = result.after
    active, activation = activate_molecular_shapes_v306(
        state, bridge, bridge.grid, mask, packet_ids=meta["packet_ids"], require_full_rank=True,
    )
    meta = dict(meta, active_shape_mask=active.tolist(), packet_ages=[a+1 for a in meta["packet_ages"]])
    return state, meta, dict(propagations=steps, activation=activation)


def _checkpoint(state, meta, record):
    return dict(record, after=_state_payload(state), metadata=meta)


def _continue(state, bridge, meta, substeps):
    tail = []
    for end in TIMES[FORK+1:]:
        state, meta, record = _interval(state, bridge, meta, end, substeps)
        tail.append(_checkpoint(state, meta, record))
    return tail


def moving_run_v309(case, frame, policy, substeps):
    """Generate a deterministic full receipt without access to future reference fields."""
    if case not in CASES or frame not in FRAMES or policy not in POLICIES:
        raise ValueError("invalid moving SOC case, frame or policy")
    if type(substeps) is not int or substeps < 1:
        raise ValueError("substeps must be a positive integer")
    state, bridge = _model(case, frame)
    meta = dict(packet_ids=["g000000"], packet_ages=[0], active_shape_mask=[True], next_packet_serial=1)
    cap = 2 if policy == "two" else 8
    used, prefix = set(), []
    for index, end in enumerate(TIMES[:FORK+1]):
        record = {}
        if index:
            state, meta, record = _interval(state, bridge, meta, end, substeps)
        if index < FORK and state.ngaussian < cap and (not index or policy == "early" or end >= .04):
            state, birth = _grow(state, bridge, meta["active_shape_mask"], used)
            record["birth"] = birth
            if birth["selected"] is not None:
                used.add(birth["selected"])
                serial = meta["next_packet_serial"]
                meta = dict(packet_ids=[*meta["packet_ids"], f"g{serial:06d}"],
                            packet_ages=[*meta["packet_ages"], 0],
                            active_shape_mask=[*meta["active_shape_mask"], False],
                            next_packet_serial=serial+1)
        prefix.append(_checkpoint(state, meta, record))

    # Commit the decision before advancing either matched continuation.
    prune = None if policy == "two" else prune_molecular_packet_v309(state, bridge, bridge.grid, **meta)
    tails = {"keep": _continue(state, bridge, meta, substeps)}
    if prune is not None:
        tails["guarded"] = _continue(prune.after, bridge, prune.receipt["after_metadata"], substeps)
    trace = dict(schema="gnd-moving-soc-trace-v0.30.9-dev", case=case, frame=frame, policy=policy,
                 substeps=substeps, operator=bridge.grid.fingerprint, prefix=prefix,
                 pruning=prune.receipt if prune else None, tails=tails)
    trace["fingerprint"] = stable_hash_v294(trace)
    return trace


def replay_moving_v309(trace):
    """Rebuild the experiment from fixture identity, including all unsuccessful trials."""
    payload = dict(trace)
    if payload.pop("fingerprint", None) != stable_hash_v294(payload):
        raise ValueError("moving SOC replay fingerprint mismatch")
    rebuilt = moving_run_v309(*(trace[k] for k in ("case", "frame", "policy", "substeps")))
    if rebuilt != trace:
        raise ValueError("moving SOC replay does not reproduce the full receipt")
    return rebuilt
