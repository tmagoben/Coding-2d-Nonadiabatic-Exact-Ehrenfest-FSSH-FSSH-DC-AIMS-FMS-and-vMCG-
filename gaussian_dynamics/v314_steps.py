"""Validate each candidate propagation before keeping its defect quadrature."""
from dataclasses import asdict

from .curved_basis_adaptation_v293 import active_parameter_indices_v293
from .molecular_active_v306 import SCHEMA_V306_ACTIVE
from .molecular_midpoint_v302 import _state_from_payload, _state_payload
from .v306_benchmark import _sealed
from .v309_benchmark import SHAPES, _diagnostics
from .v313_candidates import _finite


def _valid_solve(d):
    return (0 <= d["scaled_midpoint_residual"] <= 1
            and 1 <= d["midpoint_metric_condition"] <= 1e10
            and 0 <= d["midpoint_svd_residual"] <= 2e-8
            and 0 <= d["midpoint_null_rhs_relative"] <= 2e-8)


def valid_diagnostics_v314(d, count):
    """Apply the v0.30.10 solver limits to a single preview's own mesh."""
    try:
        return (isinstance(d, dict) and type(count) is int and count > 0
                and type(d["microsteps"]) is int and d["microsteps"] == count
                and len(d) == 7 and all(_finite(v) for v in d.values()) and _valid_solve(d)
                and 0 <= d["norm_drift"] < 2e-6 and 0 <= d["energy_hartree_drift"] < 1e-6)
    except (KeyError, OverflowError):
        return False


def _check_transport(step):
    centers = zip(step["before"]["q"], step["after"]["q"], step["center_transport_audits"], strict=True)
    for q0, q1, record in centers:
        if q0 == q1:
            if record != dict(kind="identity", start=q0, end=q1):
                raise ValueError("missing preview identity transport")
        else:
            audit = record["audit"]
            if (record["kind"] != "audited-segment" or audit["passed"] is not True
                    or audit["bridge_fingerprint"] != step["bridge_fingerprint"]
                    or audit["start"] != q0 or audit["end"] != q1):
                raise ValueError("inconsistent preview transport")


def compact_steps_v314(steps, start, mask, times, settings, operator):
    """Check a fixed-topology continuation, starting from a freshly embedded child."""
    try:
        return _compact_steps(steps, start, mask, times, settings, operator)
    except (KeyError, TypeError, IndexError, AttributeError, OverflowError) as exc:
        raise ValueError("malformed preview receipt") from exc


def _compact_steps(steps, start, mask, times, settings, operator):
    if not steps or len(steps) != len(times):
        raise ValueError("incomplete preview mesh")
    state = _state_from_payload(start)
    indices = active_parameter_indices_v293(state, mask).tolist()
    if (state.ndim != 1 or state.nstate != 4 or _state_payload(state) != start
            or mask != [True] + [False]*(state.ngaussian-1)):
        raise ValueError("invalid preview state or shape mask")
    cfg = asdict(settings.validate())
    previous, obs = start, steps[0]["before_observables"]
    bridge = steps[0]["bridge_fingerprint"]
    for step, target in zip(steps, times, strict=True):
        after = step["after"]
        if (step["schema"] != SCHEMA_V306_ACTIVE or not _sealed(step)
                or step["bridge_fingerprint"] != bridge or step["hamiltonian_fingerprint"] != operator
                or step["settings"] != cfg or step["before"] != previous
                or step["before_observables"] != obs or after["time_au"] != target
                or step["dt"] <= 0 or step["dt"] != target - previous["time_au"]):
            raise ValueError("inconsistent preview propagation")
        if (step["require_full_rank"] is not True or step["active_shape_mask"] != mask
                or any(type(v) is not bool for v in step["active_shape_mask"])
                or step["active_parameter_indices"] != indices
                or any(type(i) is not int for i in step["active_parameter_indices"])
                or type(step["midpoint_metric_rank"]) is not int or step["midpoint_metric_rank"] != len(indices)):
            raise ValueError("incorrect preview tangent or metric rank")
        # Maxima alone can conceal a negative residual on an intermediate step.
        if (type(step["iterations"]) is not int or not 1 <= step["iterations"] <= settings.maximum_iterations
                or not all(_finite(step[k]) and step[k] >= 0 for k in (
                    "midpoint_residual_inf", "midpoint_tdse_defect_norm", "scaled_midpoint_residual",
                    "midpoint_svd_residual", "midpoint_null_rhs_relative", "midpoint_metric_condition"))
                or not _valid_solve(step)):
            raise ValueError("invalid preview solve or TDSE defect")
        actual = _state_from_payload(after)
        if (actual.nstate != 4 or _state_payload(actual) != after
                or any(after[k][1:] != start[k][1:] for k in SHAPES)):
            raise ValueError("preview changed a dormant shape or the packet count")
        for values in (obs, step["after_observables"]):
            if not (_finite(values["norm"]) and values["norm"] > 0 and _finite(values["energy_hartree"])):
                raise ValueError("invalid preview observable")
        _check_transport(step)
        previous, obs = after, step["after_observables"]
    diagnostics = _diagnostics(steps)
    if not valid_diagnostics_v314(diagnostics, len(times)):
        raise ValueError("preview exceeded solver limits")
    return dict(defects=[step["midpoint_tdse_defect_norm"] for step in steps], diagnostics=diagnostics)
