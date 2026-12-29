"""Matched SOC controls. Scores are computed only after decisions are final."""
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import product
import multiprocessing
from pathlib import Path
import platform

import numpy as np
import scipy

from .analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from .molecular_midpoint_v302 import _state_from_payload
from .pre_ml_contract_v294 import stable_hash_v294
from .v306_benchmark import _sealed
from .v308_basis import GRID, MAX_CONDITION
from .v308_reference import CASES, COMMON, REFERENCE_STEPS, fd, hamiltonian, norm, order, sine_split, triplet
from .v308_spatial import FRAMES, physical_field_v308
from .v309_benchmark import LEVELS, SHAPES, _diagnostics
from .v309_moving import BIRTH_LIMIT, CFG, TIMES
from .v310_controls import SCHEDULES, SEQUENCES, generate_trace

SCHEMA = "gnd-matched-soc-controls-v0.30.10-dev"
JOBS = tuple(product(CASES, FRAMES, SEQUENCES, SCHEDULES, LEVELS))
# Each contrast reports the second arm relative to the first.
PAIRS = {"eighth_packet": ("early_7", "early_8"),
         "earlier_births": ("delayed_7", "early_7"),
         "activation": ("delayed_7", "delayed_7_active")}
# Compare states through the last checkpoint before paths can diverge.
# At index 7 the activation decision changes the mask but not the state.
SHARED_THROUGH = {"eighth_packet": 5, "earlier_births": 0, "activation": 7}


def _geometry(case, slot):
    q, p = CASES[case]
    kind, signed = slot.split(":")
    if kind == "position":
        q += int(signed)/np.sqrt(1.1)
    elif kind == "momentum":
        p += int(signed)*np.sqrt(1.1)
    else:
        raise ValueError("invalid displacement")
    return [float(q), float(p), 1.1, .08]


def _shape(state, index):
    return [state["q"][index][0], state["p"][index][0], state["width_matrices"][index][0][0],
            state["chirp_matrices"][index][0][0]]


def _compact(trace):
    """Check the integration and record proposed and applied activations separately."""
    steps, births, proposals, applied = [], [], [], []
    mask = [True]
    born_at = [0]
    previous = None
    for i, cp in enumerate(trace["checkpoints"]):
        if cp["time"] != TIMES[i] or cp["state"]["time_au"] != TIMES[i]:
            raise ValueError("unexpected physical checkpoint")
        if i:
            dim = 8*len(mask)+4*sum(mask)
            targets = np.linspace(TIMES[i-1], TIMES[i], trace["substeps"]+1)
            for p, t in zip(cp["propagations"], targets[1:], strict=True):
                if (p["before"] != previous or p["after"]["time_au"] != t
                        or p["active_shape_mask"] != mask or p["require_full_rank"] is not True
                        or p["midpoint_metric_rank"] != dim or len(p["active_parameter_indices"]) != dim):
                    raise ValueError("propagation continuity or active rank failure")
                if any(previous[k][j] != p["after"][k][j] for k in SHAPES
                       for j, active in enumerate(mask) if not active):
                    raise ValueError("dormant shape motion")
                previous = p["after"]
                steps.append(p)
            trial = cp["activation"]
            if (trial["state_fingerprint"] != stable_hash_v294(previous) or trial["mask_before"] != mask
                    or trial["require_full_rank"] is not True):
                raise ValueError("unbound activation proposal")
            proposed = trial["mask_after"]
            if proposed != mask:
                proposals.append([i, proposed])
            if trace["arm"] == "delayed_7_active":
                if proposed != mask:
                    applied.append([i, proposed])
                mask = proposed
        if cp["applied_before_birth"] != mask:
            raise ValueError("wrong shape intervention")
        event = cp.get("birth")
        if event:
            trial, = event["trials"]
            shape = _geometry(trace["case"], event["requested"])
            geometry = [float(np.asarray(event["geometry"][k]).item()) for k in SHAPES]
            if (trial["slot"] != event["requested"] or geometry != shape
                    or event["selected"] != (trial["slot"] if trial["reason"] == "admitted" else None)):
                raise ValueError("unmatched prescribed geometry")
            births.append(dict(index=i, geometry=shape, **trial))
        if event and event["selected"]:
            if (_shape(cp["state"], -1) != shape
                    or any(cp["state"][k][-1] != [0.]*4 for k in ("coefficients_real", "coefficients_imag"))
                    or (i and any(cp["state"][k][:-1] != previous[k]
                                  for k in (*SHAPES, "coefficients_real", "coefficients_imag")))):
                raise ValueError("inexact newborn embedding")
            mask = [*mask, False]
            born_at.append(i)
        elif previous != cp["state"]:
            raise ValueError("state changed outside an accepted birth")
        if (cp["metadata"]["active_shape_mask"] != mask
                or cp["metadata"]["packet_ages"] != [i-j for j in born_at]
                or cp["metadata"]["next_packet_serial"] != len(mask)
                or cp["metadata"]["packet_ids"] != [f"g{j:06d}" for j in range(len(mask))]):
            raise ValueError("wrong packet metadata")
        previous = cp["state"]
    row = {k: trace[k] for k in ("case", "frame", "sequence", "arm", "substeps", "status", "operator")}
    prefixes = {
        k: stable_hash_v294([c["state"] for c in trace["checkpoints"][:SHARED_THROUGH[k]+1]])
        for k, arms in PAIRS.items() if trace["arm"] in arms
    }
    return dict(row, trace_fingerprint=trace["fingerprint"], last_state=previous, births=births,
                proposed=proposals, applied=applied, prefixes=prefixes, diagnostics=_diagnostics(steps))


def _job(job, directory):
    trace = generate_trace(job, directory)
    row = dict(_compact(trace), replayed=True)
    return dict(row, fingerprint=stable_hash_v294(row))


def _blocked_metric(row, gauge):
    """Reconstruct the rejected tangent in the fixed spin frame.

    Use the SVD of the real rectangular Jacobian directly, independent of
    the native normal-equation solver and its grid-link representation.
    """
    s = _state_from_payload(row["last_state"])
    x = GRID.x
    columns = []
    for i in range(s.ngaussian+1):
        q, p, w, b = (_shape(row["last_state"], i) if i < s.ngaussian else
                      _geometry(row["case"], row["births"][-1]["slot"]))
        z = x-q
        g = (w/np.pi)**.25*np.exp(-.5*(w-1j*b)*z*z+1j*p*z)
        u = np.eye(4) if gauge is None else gauge.matrix([q])
        basis = g[:, None, None]*u
        for col in basis.transpose(2, 0, 1):
            columns.extend([col, 1j*col])
        if i == s.ngaussian:
            continue  # the trial child has only coefficient columns
        c = s.coefficients[i]
        field = g[:, None]*(u@c)
        du = 0. if gauge is None else g[:, None]*(gauge.derivatives([q])[0]@c)
        columns.extend([((w-1j*b)*z-1j*p)[:, None]*field+du, 1j*z[:, None]*field,
                        (.25-.5*w*z*z)[:, None]*field, .5j*z[:, None]**2*field])
    j = np.sqrt(GRID.h)*np.array(columns).reshape(len(columns), -1).T
    psi = physical_field_v308(s, x, gauge).ravel()
    rhs = (j.conj().T @ (np.sqrt(GRID.h)*(hamiltonian(GRID)@psi))).imag
    _, sigma, vh = np.linalg.svd(np.vstack([j.real, j.imag]), full_matrices=False)
    cutoff = max(1e-12, 1e-10*sigma[0]**2)
    keep = sigma**2 > cutoff
    return dict(rank=int(keep.sum()), dimension=len(columns), cutoff=float(cutoff),
                null_rhs_relative=float(np.linalg.norm(vh[~keep]@rhs)/np.linalg.norm(rhs)))


def _validate_row(row):
    """Check the pilot's observed schedule, including the infeasible arm."""
    active = row["arm"] == "delayed_7_active"
    blocked = active and row["sequence"] == "A"
    stop = 8 if blocked else len(TIMES)-1
    schedule = [i for i in SCHEDULES[row["arm"]] if i <= stop]
    if (row["status"] != ("blocked" if blocked else "complete")
            or row["last_state"]["time_au"] != TIMES[stop]
            or [b["index"] for b in row["births"]] != schedule):
        raise ValueError("incomplete or incorrect schedule")
    expected = [[7, [True, True]]] if active else []
    if row["applied"] != expected or (active and row["proposed"] != expected):
        raise ValueError("activation mismatch")
    if not active:
        last = 10 if row["sequence"] == "A" else 16
        indices = range(7, last+1) if row["arm"] == "delayed_7" else ()
        for index in indices:
            size = 1+sum(i < index for i in schedule)
            expected.append([index, [True, True]+[False]*(size-2)])
        if row["proposed"] != expected:
            raise ValueError("unmatched activation proposals")
    count = 1
    for j, b in enumerate(row["births"]):
        slot = SEQUENCES[row["sequence"]][j]
        if b["slot"] != slot or b["geometry"] != _geometry(row["case"], slot):
            raise ValueError("birth geometry mismatch")
        if blocked and b["index"] == stop:
            if b["reason"] != "metric_rejected":
                raise ValueError("expected the incompatible metric to block birth")
            continue
        count += 1
        dim = 8*count + 4*(1+int(active and b["index"] >= 7))
        if (b["reason"] != "admitted" or b["rank"] != dim or b["dimension"] != dim or b["block_rank"] != 8
                or not 1 <= b["condition"] <= BIRTH_LIMIT or not 1 <= b["basis_condition"] < MAX_CONDITION
                or not 0 <= b["state_loss"] <= 1e-24 or abs(b["energy_jump_hartree"]) > 1e-12
                or b["predicted_gain"] < CFG.minimum_predicted_residual_reduction
                or not np.isclose(b["measured_gain"], b["predicted_gain"], rtol=1e-5, atol=1e-14)):
            raise ValueError("birth audit failed")
    s = _state_from_payload(row["last_state"])
    if (s.ngaussian, s.nstate, s.ndim) != (count, 4, 1):
        raise ValueError("endpoint packet budget mismatch")
    for i in range(1, count):
        fixed = _shape(row["last_state"], i) == row["births"][i-1]["geometry"]
        if fixed == (active and i == 1):
            raise ValueError("shape motion contradicts the intervention")
    d = row["diagnostics"]
    return (row["replayed"] is True and d["microsteps"] == stop*row["substeps"]
            and 0 <= d["scaled_midpoint_residual"] <= 1 and 1 <= d["midpoint_metric_condition"] <= 1e10
            and 0 <= d["midpoint_svd_residual"] <= 2e-8 and 0 <= d["midpoint_null_rhs_relative"] <= 2e-8
            and 0 <= d["norm_drift"] < 2e-6 and 0 <= d["energy_hartree_drift"] < 1e-6)


def _endpoint_metrics(row, gauge, exact, common):
    state = _state_from_payload(row["last_state"])
    grid_field = physical_field_v308(state, GRID.x, gauge)
    if row["status"] == "blocked":
        return grid_field, None
    common_field = physical_field_v308(state, COMMON.x, gauge)
    return grid_field, dict(grid_error=norm(grid_field-exact, GRID.h),
                            sine_error=norm(common_field-common, COMMON.h),
                            triplet_error=abs(triplet(grid_field, GRID.h)-triplet(exact, GRID.h)),
                            norm_squared=norm(grid_field, GRID.h)**2)


def _contrast(left, right):
    """Report paired changes and withhold comparisons for incomplete arms."""
    if left is None or right is None:
        return None
    changes = {}
    for key in ("grid_error", "sine_error"):
        a, b = left[key], right[key]
        changes[key] = dict(difference=b-a, reduction_percent=100*(1-b/a) if a > 0 else None)
    return changes


def audit_controls_v310(rows):
    """Reconstruct both physical references, convergence and blocked metric checks."""
    if [(r["case"], r["frame"], r["sequence"], r["arm"], r["substeps"]) for r in rows] != list(JOBS):
        raise ValueError("incomplete, duplicated or unordered control grid")
    if not all(_sealed(r) for r in rows):
        raise ValueError("control row integrity failure")
    if len({r["trace_fingerprint"] for r in rows}) != len(JOBS):
        raise ValueError("duplicate control receipt")
    for frame in FRAMES:
        if len({r["operator"] for r in rows if r["frame"] == frame}) != 1:
            raise ValueError("inconsistent physical operator within frame")
    solver = [_validate_row(r) for r in rows]
    by_job = dict(zip(JOBS, rows, strict=True))
    gates = dict(solver_and_replay=all(solver))
    measurements = {}
    gauge = analytic_soc_fixture_v307()[3]
    for case, (q, p) in CASES.items():
        exact = fd(GRID, q, p)
        common = sine_split(COMMON, q, p, REFERENCE_STEPS)
        for seq in SEQUENCES:
            label = f"{case}/{seq}"
            arms = {}
            for frame, n in product(FRAMES, LEVELS):
                for key, (left, right) in PAIRS.items():
                    a, b = (by_job[case, frame, seq, arm, n] for arm in (left, right))
                    if a["operator"] != b["operator"] or a["prefixes"][key] != b["prefixes"][key]:
                        raise ValueError("paired paths differ before intervention")
            for arm in SCHEDULES:
                tag = label + "/" + arm
                fields, scores, rejected = {}, {}, {}
                for frame, n in product(FRAMES, LEVELS):
                    row = by_job[case, frame, seq, arm, n]
                    transform = gauge if frame == "moving" else None
                    key = f"{frame}-{n}"
                    fields[frame, n], scores[key] = _endpoint_metrics(row, transform, exact, common)
                    if scores[key] is None:
                        rejected[key] = _blocked_metric(row, transform)
                # Applied masks, accepted slots and their physical times have already
                # been checked against the same schedule in _validate_row.
                errors = [norm(fields["fixed", n]-fields["moving", n], GRID.h) for n in LEVELS]
                gates[tag+"/gauge"] = max(errors) < 1e-6
                if rejected:
                    gates[tag+"/blocked_metric"] = len(rejected) == 6 and all(
                        r["rank"] < r["dimension"] == 32 and r["null_rhs_relative"] > 2e-8
                        for r in rejected.values())
                    arms[arm] = dict(endpoints=None, gauge_errors_at_stop=errors, blocked_metric=rejected)
                    continue
                refinement = {}
                for frame in FRAMES:
                    coarse, medium, fine = (fields[frame, n] for n in LEVELS)
                    d = [norm(coarse-medium, GRID.h), norm(medium-fine, GRID.h)]
                    refinement[frame] = dict(differences=d, order=order(*d))
                gates[tag+"/time"] = all(
                    r["order"] is not None and 1.8 < r["order"] < 2.2 and max(r["differences"]) < 2e-6
                    for r in refinement.values())
                gates[tag+"/reference"] = all(
                    s["grid_error"] < 1e-3 and s["sine_error"] < 1e-3 and s["triplet_error"] < 1e-5
                    and abs(s["norm_squared"]-1) < 2e-6 for s in scores.values())
                arms[arm] = dict(endpoints=scores, gauge_errors=errors, refinement=refinement)
            def fine_score(arm):
                scores = arms[arm]["endpoints"]
                return scores[f"fixed-{LEVELS[-1]}"] if scores is not None else None
            contrasts = {k: _contrast(fine_score(left), fine_score(right))
                         for k, (left, right) in PAIRS.items()}
            measurements[label] = dict(arms=arms, fine_fixed_contrasts=contrasts)
    return measurements, {key: bool(value) for key, value in gates.items()}


def report_v310(rows):
    measurements, gates = audit_controls_v310(rows)
    return dict(schema=SCHEMA, runtime=dict(python=platform.python_version(), numpy=np.__version__,
                                           scipy=scipy.__version__),
                sequences=SEQUENCES, birth_indices=SCHEDULES, contrasts=PAIRS, times=TIMES,
                substeps=LEVELS, grid=dict(half_domain=GRID.L, spacing=GRID.h),
                rows=rows, measurements=measurements, gates=gates, passed=all(gates.values()),
                completed=sum(r["status"] == "complete" for r in rows),
                blocked=sum(r["status"] == "blocked" for r in rows),
                continuum_certified=False, dataset_certified=False, training_eligible=False)


def run_v310_campaign(*, workers=2, trace_directory=None):
    if type(workers) is not int or workers < 1:
        raise ValueError("workers must be a positive integer")
    if trace_directory is not None:
        trace_directory = Path(trace_directory)
        trace_directory.mkdir(parents=True, exist_ok=True)
        if any(trace_directory.iterdir()):
            raise ValueError("use a new or empty trace directory")
    task = partial(_job, directory=trace_directory)
    if workers == 1:
        return report_v310(list(map(task, JOBS)))
    with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as pool:
        rows = list(pool.map(task, JOBS))
    return report_v310(rows)
