"""One guarded packet removal from a moving, partially active Gaussian basis."""
from dataclasses import asdict, dataclass

import numpy as np

from .curved_basis_adaptation_v292 import CurvedBasisSettingsV292, _weighted_flat
from .curved_basis_adaptation_v293 import TDVPMetricErrorV293, _remove_target
from .molecular_admission_v305 import _energy, _metadata, _project_event
from .molecular_hamiltonian_v301 import build_molecular_tdvp_snapshot_v301
from .molecular_midpoint_v302 import _state_payload
from .molecular_spawn_v304 import _checkpoint_connection
from .pre_ml_contract_v294 import stable_hash_v294


@dataclass(frozen=True)
class MolecularPruningV309:
    after: object
    receipt: dict


def _centered_velocity(state, bridge, grid, mask, energy):
    """Weighted physical field derivative in the source state's rotating frame."""
    evaluation = build_molecular_tdvp_snapshot_v301(state, bridge, grid, active_shape_mask=mask)
    snapshot = evaluation.snapshot
    if snapshot.solve_receipt.rank != snapshot.jacobian.shape[1]:
        raise TDVPMetricErrorV293("pruning requires a full-rank active metric")
    psi = _weighted_flat(evaluation.psi, grid.quadrature)
    return snapshot.jacobian @ snapshot.velocity + 1j * energy * psi


def prune_molecular_packet_v309(
    state, bridge, hamiltonian, *, packet_ids, packet_ages, active_shape_mask,
    next_packet_serial, protected_id="g000000", minimum_age=1, maximum_action_error=.01,
    settings=CurvedBasisSettingsV292(),
):
    """Try each eligible deletion independently and apply at most one.

    The explicit age and protected ID replace population-based screening. Even
    dormant shape blocks have active coefficients. The inherited projection
    and energy limits still apply before the centered velocity comparison.
    """
    state.validate(require_normalized=False)
    settings.validate()
    ids, ages, mask, serial = _metadata(
        state, packet_ids, packet_ages, active_shape_mask, next_packet_serial,
    )
    if protected_id not in ids:
        raise ValueError("protected packet ID must be present")
    if type(minimum_age) is not int or minimum_age < 0:
        raise ValueError("minimum_age must be a nonnegative integer")
    if (isinstance(maximum_action_error, (bool, np.bool_))
            or not np.isfinite(maximum_action_error) or maximum_action_error < 0):
        raise ValueError("maximum_action_error must be finite and nonnegative")

    def metadata(indices):
        return dict(packet_ids=[ids[i] for i in indices], packet_ages=[ages[i] for i in indices],
                    active_shape_mask=[mask[i] for i in indices], next_packet_serial=serial)

    connection = _checkpoint_connection(bridge)
    energy = _energy(state, connection, hamiltonian)
    baseline = _centered_velocity(state, bridge, hamiltonian, mask, energy)
    scale = float(np.linalg.norm(baseline))
    if not np.isfinite(scale) or scale <= 1e-12:
        raise ValueError("relative centered velocity error is undefined")

    trials, eligible = [], []
    for i in sorted(range(len(ids)), key=ids.__getitem__):
        if not settings.inherited.prune_enabled or ids[i] == protected_id or ages[i] < minimum_age:
            continue
        keep, target = _remove_target(state, i)
        projected, audit = _project_event(state, target, connection, hamiltonian, settings, energy)
        projection = audit["projection"]
        trial = dict(packet_id=ids[i], reason=audit["outcome"],
                     state_loss=projection["relative_loss"] if projection else None,
                     basis_condition=projection["condition_number"] if projection else None,
                     energy_jump_hartree=audit["energy_jump_hartree"], action_error=None)
        trials.append(trial)
        if projected is None:
            continue
        retained = metadata(keep)
        try:
            velocity = _centered_velocity(
                projected, bridge, hamiltonian, retained["active_shape_mask"], energy,
            )
        except TDVPMetricErrorV293:
            trial["reason"] = "metric_rejected"
            continue
        error = float(np.linalg.norm(velocity - baseline) / scale)
        if not np.isfinite(error):
            raise ValueError("nonfinite centered velocity error")
        trial.update(action_error=error, reason="action_rejected")
        if error <= maximum_action_error:
            trial["reason"] = "not_selected"
            eligible.append((trial, projected, retained))

    before = metadata(range(len(ids)))
    after, retained, removed = state, before, None
    if eligible:
        # Trials are already ordered by stable packet ID. Resolve roundoff ties
        # relative to the global minimum, independently of input packet order.
        best = min(t["action_error"] for t, _, _ in eligible)
        winner, after, retained = next(x for x in eligible if x[0]["action_error"] <= best + 1e-12)
        winner["reason"] = "admitted"
        removed = winner["packet_id"]

    receipt = dict(
        schema="gnd-molecular-pruning-v0.30.9-dev", hamiltonian_fingerprint=hamiltonian.fingerprint,
        settings=asdict(settings), minimum_age=minimum_age, maximum_action_error=maximum_action_error,
        protected_id=protected_id, energy_before_hartree=energy, centered_velocity_norm=scale,
        event_kind="prune" if removed else "none", removed_packet_id=removed, trials=trials,
        before_metadata=before, after_metadata=retained, before=_state_payload(state),
        after=_state_payload(after),
    )
    receipt["fingerprint"] = stable_hash_v294(receipt)
    return MolecularPruningV309(after, receipt)
