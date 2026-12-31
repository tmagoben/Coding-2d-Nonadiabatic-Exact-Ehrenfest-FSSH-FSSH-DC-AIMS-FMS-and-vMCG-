"""Independent audit of the complete, ordered v0.30.9 spinor birth search."""
import math

from .v308_basis import MAX_CONDITION, SCALES
from .v309_moving import BIRTH_LIMIT, CFG
from .v310_matched import COUNT


# Preserve tie order independently of the generator used by the propagator.
SLOTS = tuple(f"{kind}:{sign*scale:+g}" for scale in SCALES
              for kind in ("momentum", "position") for sign in (-1, 1))
_LABELS = {"slot", "reason"}
_METRIC = _LABELS | {"rank", "dimension", "condition"}
_SCORE = _METRIC | {"basis_condition", "block_rank", "predicted_gain", "measured_gain"}
_ELIGIBLE = _SCORE | {"state_loss", "energy_jump_hartree"}


def _finite(value):
    return type(value) in (int, float) and math.isfinite(value)


def _valid_trial(row, dimension):
    reason = row.get("reason")
    if row.keys() == _LABELS:
        # An exception in the trial solve leaves no numerical diagnostics.
        return reason == "metric_rejected"
    if not _METRIC.issubset(row):
        return False
    rank, condition = row["rank"], row["condition"]
    if (type(row["dimension"]) is not int or row["dimension"] != dimension
            or type(rank) is not int or not 0 <= rank <= dimension
            or not _finite(condition) or condition < 1):
        return False
    if rank != dimension or condition > BIRTH_LIMIT:
        return row.keys() == _METRIC and reason == "metric_rejected"
    if reason == "basis_rejected":
        return row.keys() == _METRIC
    if not _SCORE.issubset(row):
        return False
    block, basis = row["block_rank"], row["basis_condition"]
    gain, measured = row["predicted_gain"], row["measured_gain"]
    if (type(block) is not int or not 0 <= block <= 8
            or not _finite(basis) or not 1 <= basis < MAX_CONDITION
            or not _finite(gain) or gain < 0 or not _finite(measured)):
        return False
    if reason == "residual_rejected":
        return row.keys() == _SCORE
    if reason not in ("admitted", "not_selected") or row.keys() != _ELIGIBLE:
        return False
    loss, jump = row["state_loss"], row["energy_jump_hartree"]
    return (block == 8 and gain >= CFG.minimum_predicted_residual_reduction
            and abs(measured-gain) <= 1e-14 + 1e-5*gain
            and _finite(loss) and 0 <= loss <= 1e-24
            and _finite(jump) and abs(jump) <= 1e-12)


def best_slot_v313(eligible):
    """Recover the unconstrained local winner in canonical trial order."""
    if not eligible:
        return None
    best = max(r["predicted_gain"] for r in eligible)
    return next(r["slot"] for r in eligible if r["predicted_gain"] >= best - 1e-14)


def validate_trials_v313(attempt, used, required_slot=None):
    """Verify all stored guards and recompute selection without trusting the winner.

    Replay remains necessary to verify unrecorded rejection diagnostics, e.g.
    the relative threshold and projected block condition at the residual gate.
    """
    if (not isinstance(attempt, dict) or attempt.keys() != {"selected", "trials"}
            or not isinstance(used, (set, frozenset)) or len(used) >= COUNT-1
            or not used.issubset(SLOTS)):
        return False
    slots = [s for s in SLOTS if s not in used]
    rows = attempt["trials"]
    if (not isinstance(rows, list) or len(rows) != len(slots)
            or (required_slot is not None and required_slot not in slots)):
        return False
    # One moving parent, all other shapes dormant, eight real coefficients per packet.
    dimension = 8*(len(used)+2) + 4
    eligible, admitted, rejected_gains = [], [], []
    for slot, row in zip(slots, rows, strict=True):
        if not isinstance(row, dict) or row.get("slot") != slot or not _valid_trial(row, dimension):
            return False
        if row["reason"] == "admitted":
            admitted.append(slot)
        if row["reason"] in ("admitted", "not_selected"):
            eligible.append(row)
        elif row["reason"] == "residual_rejected" and row["block_rank"] == 8:
            rejected_gains.append(row["predicted_gain"])
    # Every full block has passed the relative spectral cutoff. For the
    # inherited settings this also bounds its Schur condition. Relative gains
    # share a denominator, so a full block cannot lose to a smaller gain by veto.
    if (eligible and rejected_gains and CFG.tangent_relative_cutoff*CFG.maximum_schur_condition_number >= 1
            and max(rejected_gains) >= min(r["predicted_gain"] for r in eligible)):
        return False
    if required_slot is not None:
        eligible = [r for r in eligible if r["slot"] == required_slot]
    if not eligible:
        return attempt["selected"] is None and not admitted
    expected = best_slot_v313(eligible)
    return admitted == [expected] and attempt["selected"] == expected
