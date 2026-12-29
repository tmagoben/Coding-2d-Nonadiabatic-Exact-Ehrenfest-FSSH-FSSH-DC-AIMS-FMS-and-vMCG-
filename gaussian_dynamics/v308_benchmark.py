"""Reconstruct spatial comparisons from native checkpoint parameters.

The audit recomputes fields and reference errors. Microstep extrema and exact
replay are recorded by the generator; compact rows are not replay transcripts.
"""
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import pairwise, product
import multiprocessing
import platform
import re

import numpy as np
import scipy

from .analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from .molecular_midpoint_v302 import _state_from_payload
from .v306_benchmark import SHAPES, _sealed
from .v307_benchmark import CHECKPOINTS_V307
from .v308_basis import run_basis_study_v308
from .v308_reference import (
    CASES, COMMON, REFERENCE_STEPS, fd, initial, norm, order,
    reference_refinement_v308, run as run_reference, sine_split, triplet,
)
from .v308_spatial import FRAMES, GRIDS, LEVELS, physical_field_v308, spatial_run_v308


JOBS = tuple(product(CASES, FRAMES, range(len(LEVELS))))
SCHEMA = "gnd-native-adaptive-soc-spatial-v0.30.8-dev"


def same_policy_v308(a, b):
    """Compare executed birth geometry and mask/topology history, not frame coefficients."""
    return (a["birth"] == b["birth"] == "spawn"
            and a["initial_mask"] == b["initial_mask"]
            and all(np.allclose(a["admitted"][k], b["admitted"][k], atol=1e-12, rtol=0)
                    for k in SHAPES)
            and len(a["checkpoints"]) == len(b["checkpoints"])
            and all(x[k] == y[k] for x, y in zip(a["checkpoints"], b["checkpoints"])
                    for k in ("time", "mask", "status", "event")))


def _lifecycle(row):
    birth = _state_from_payload(row["admitted"])
    steps = row["checkpoints"]
    if (row["birth"] != "spawn" or birth.ngaussian != 2 or birth.time_au != 0
            or row["initial_mask"] != [True, False] or np.linalg.norm(birth.coefficients[1]) >= 1e-10
            or not 0 <= row["projection_loss"] <= 2e-7 or abs(row["energy_jump"]) > 2e-6
            or len(row["gains"]) != 4 or row["selected"] != int(np.argmax(row["gains"]))
            or tuple(s["time"] for s in steps) != CHECKPOINTS_V307):
        return False
    for i, step in enumerate(steps):
        if (step["after"]["time_au"] != step["time"] or step["mask"] != [True, i > 0]
                or step["event"] != ("none" if i else None)
                or step["status"] != ("evaluated" if i else "deferred_dormant_shapes")
                or len(step["after"]["q"]) != 2):
            return False
    return (steps[1]["decisions"] == ["activation_gates_passed"]
            and all(s["after"][k][1] == row["admitted"][k][1] for s in steps[:2] for k in SHAPES)
            and any(not np.allclose(steps[-1]["after"][k][1], row["admitted"][k][1],
                                    rtol=0, atol=1e-6) for k in SHAPES))


def _solver(row):
    d = row["diagnostics"]
    return (d["substep_count"] == 4*row["substeps"]
            and 0 <= d["max_scaled_midpoint_residual"] <= 1
            and 1 <= d["max_midpoint_metric_condition"] <= 1e10
            and 0 <= d["max_midpoint_svd_residual"] <= 2e-8
            and 0 <= d["max_midpoint_null_rhs_relative"] <= 2e-8
            and 0 <= d["max_norm_drift"] < 2e-6 and 0 <= d["max_energy_hartree_drift"] < 1e-6)


def _differences(rows, fields):
    pairs = list(pairwise(rows))
    matches = [same_policy_v308(a, b) for a, b in pairs]
    delta = [norm(a-b, COMMON.h) for a, b in pairwise(fields)]
    # The last pair is a timestep change. Only triples at fixed walls and
    # identical executed schedules can be used to estimate spatial order.
    return dict(adjacent_differences=delta, comparable_pairs=matches,
                small_box_order=order(*delta[:2]) if all(matches[:2]) else None,
                large_box_order=order(*delta[4:6]) if all(matches[4:6]) else None)


def audit_spatial_v308(rows):
    """Check exact coverage, then independently reconstruct physical fields and orders."""
    if [(r["case"], r["frame"], r["level"]) for r in rows] != list(JOBS):
        raise ValueError("incomplete or reordered spatial campaign")
    for r in rows:
        mesh, n = LEVELS[r["level"]]
        if not _sealed(r) or (r["half_domain"], r["spacing"], r["substeps"]) != (mesh.L, mesh.h, n):
            raise ValueError("spatial receipt integrity or mesh mismatch")
    gates = {
        "native_birth_activation_motion": all(map(_lifecycle, rows)),
        "midpoint_metric_and_conservation": all(map(_solver, rows)),
        "physical_replays": all(r["replayed"] is (True if r["level"] == 0 else None) for r in rows),
        "independent_operator_and_field": all(0 <= r["operator_error"] < 1e-10
                                               and 0 <= r["evaluator_error"] < 1e-10 for r in rows),
    }
    gauge = analytic_soc_fixture_v307()[3]
    measurements = {}
    for case, (q, p) in CASES.items():
        reference = sine_split(COMMON, q, p, REFERENCE_STEPS)
        sensitivity = reference_refinement_v308(q, p)
        exact = {mesh: fd(mesh, q, p) for mesh in GRIDS}
        data = dict(reference_refinement=sensitivity,
                    reference_triplet_population=triplet(reference, COMMON.h))
        gates[f"{case}:independent_refinement"] = max(sensitivity.values()) < 1e-8
        groups, fields = {}, {}
        for frame in FRAMES:
            transform = gauge if frame == "moving" else None
            group = [r for r in rows if (r["case"], r["frame"]) == (case, frame)]
            groups[frame] = group
            endpoints, grid_errors, starts = [], [], []
            for row, (mesh, _) in zip(group, LEVELS, strict=True):
                state = _state_from_payload(row["checkpoints"][-1]["after"])
                born = _state_from_payload(row["admitted"])
                starts.append(norm(physical_field_v308(born, COMMON.x, transform)
                                   - initial(COMMON.x, q, p), COMMON.h))
                endpoints.append(physical_field_v308(state, COMMON.x, transform))
                grid_errors.append(norm(physical_field_v308(state, mesh.x, transform)-exact[mesh], mesh.h))
            fields[frame] = endpoints
            values = _differences(group, endpoints)
            values["common_errors"] = [norm(f-reference, COMMON.h) for f in endpoints]
            values["triplet_populations"] = [triplet(f, COMMON.h) for f in endpoints]
            data[frame] = values
            tag = f"{case}/{frame}"
            gates[tag + ":native_reference"] = (max(starts) < 1e-10 and max(grid_errors) < .002
                and np.allclose(grid_errors, [r["grid_reference_error"] for r in group], rtol=0, atol=1e-10))
            spatial = values["large_box_order"]
            gates[tag + ":large_box_order"] = spatial is not None and 1.8 < spatial < 2.2
            gates[tag + ":domain_and_time"] = (
                all(values["comparable_pairs"][3:]) and values["adjacent_differences"][3] < 1e-5
                and values["adjacent_differences"][-1] < 1e-6)
            gates[tag + ":finest_endpoint"] = (values["common_errors"][6] < 5e-4
                and abs(values["triplet_populations"][6] - data["reference_triplet_population"]) < 1e-5)
        differences = [norm(a-b, COMMON.h) for a, b in zip(fields["fixed"], fields["moving"])]
        data["gauge_differences"] = differences
        gates[f"{case}:gauge"] = (max(differences) < 1e-7
            and all(same_policy_v308(a, b) for a, b in zip(groups["fixed"], groups["moving"])))
        measurements[case] = data
    return measurements, {k: bool(v) for k, v in gates.items()}


def _job(job, trace_directory):
    return spatial_run_v308(*job, trace_directory=trace_directory)


def run_v308_campaign(*, generation_commit, workers=2, trace_directory=None):
    if not isinstance(generation_commit, str) or not re.fullmatch("[a-f0-9]{40}", generation_commit):
        raise ValueError("a full source commit SHA is required")
    if type(workers) is not int or workers < 1:
        raise ValueError("workers must be a positive integer")
    task = partial(_job, trace_directory=trace_directory)
    if workers == 1:
        rows = list(map(task, JOBS))
    else:
        with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as pool:
            rows = list(pool.map(task, JOBS))
    measurements, gates = audit_spatial_v308(rows)
    reference, basis = run_reference(), run_basis_study_v308()
    gates.update(reference=reference["passed"], fixed_geometry_budget=basis["passed"])
    return dict(schema=SCHEMA, generation_commit=generation_commit,
                runtime=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                reference=reference, rows=rows, measurements=measurements, basis=basis,
                gates=gates, passed=all(gates.values()),
                continuum_certified=False, dataset_certified=False, training_eligible=False)
