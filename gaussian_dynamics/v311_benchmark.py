"""Paired SOC comparisons with a fixed, independently rescored v0.30.10 control."""
from itertools import product
import platform

import numpy as np
import scipy
from scipy.sparse.linalg import expm_multiply

from .analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from .molecular_midpoint_v302 import _state_from_payload
from .pre_ml_contract_v294 import stable_hash_v294
from .v308_basis import GRID
from .v308_reference import CASES, COMMON, REFERENCE_STEPS, hamiltonian, initial
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v309_moving import TIMES
from .v310_benchmark import _audit_pairs
from .v310_matched import ARMS, COUNT, FORK, JOBS as CONTROL_JOBS, SCHEDULES, SLOTS
from .v311_births import JOBS, PLANS, birth_rows_v311
from .v311_projection import birth_transfer_v311, projection_errors_v311

SCHEMA = "gnd-birth-order-v0.30.11-dev"
# Identity of the published v0.30.10 control rows, excluding derived scores.
CONTROL_HASH = "af6db2426afc5651fae8939d1cf780b3aa0a01e129a86ecddf59d86a0a5a27b5"
CONTROL_PLANS = {name: (indices, SLOTS) for name, indices in SCHEDULES.items()}
CONTRASTS = {
    "order_early": ("early", "swap_early"),
    "order_delayed": ("delayed", "swap_delayed"),
    "spacing_early": ("swap_early", "closer_early"),
    "spacing_delayed": ("swap_delayed", "closer_delayed"),
    "advance_second_child": ("closer_delayed", "advance_one"),
    "remaining_births": ("advance_one", "closer_early"),
}
COMPONENTS = ("total", "floor", "in_span")


def _difference(before, after):
    """Signed changes in squared error add, unlike changes in the three norms."""
    return {k: after[k]**2 - before[k]**2 for k in COMPONENTS}


def _effects(cells):
    result = {}
    for key, (before, after) in CONTRASTS.items():
        result[key] = {}
        for arm in ARMS:
            a = cells[before][arm]["components"]
            b = cells[after][arm]["components"]
            result[key][arm] = {grid: _difference(a[grid], b[grid]) for grid in a}
    return result


def _component_checks(endpoints, name, arm):
    for n in LEVELS:
        pair = [endpoints[f"{frame}-{n}"][name][arm] for frame in FRAMES]
        for grid in ("grid", "sine"):
            a, b = [v["components"][grid] for v in pair]
            if any(abs(a[key]-b[key]) >= 1e-6 for key in COMPONENTS):
                return False
            for v in pair:
                d = v["components"][grid]
                if d["rank"] != COUNT or abs(d["total"] - v[grid+"_error"]) > 1e-12:
                    return False
    return True


def _arrivals(case, rows):
    """Score the first post-initial birth against an independent FD exponential."""
    operator = hamiltonian(GRID)
    psi0 = initial(GRID.x, *CASES[case]).ravel()
    gauge = analytic_soc_fixture_v307()[3]
    refs, events, states = {}, {}, {}
    for row in rows:
        if row["case"] != case:
            continue
        name, frame, n = row["timing"], row["frame"], row["substeps"]
        t = TIMES[PLANS[name][0][1]]
        if t not in refs:
            refs[t] = expm_multiply(-1j*t*operator, psi0).reshape(-1, 4)
        key = f"{frame}-{n}-{t}"
        # All plans at the same clock must share the entire first embedding.
        if key in states:
            if states[key] != row["arrival"]:
                raise ValueError("inconsistent arrival for a shared prefix")
            continue
        states[key] = row["arrival"]
        before, after = (_state_from_payload(states[key][k]) for k in ("before", "after"))
        if (before.time_au != t or before.ngaussian != 2
                or not np.array_equal(after.q[-1], before.q[0])
                or not np.allclose(after.p[-1], before.p[0]-2*np.sqrt(before.width_matrices[0, 0, 0]),
                                   rtol=0, atol=1e-14)
                or not np.array_equal(after.width_matrices[-1], before.width_matrices[0])
                or not np.array_equal(after.chirp_matrices[-1], before.chirp_matrices[0])):
            raise ValueError("incorrect second-child geometry or clock")
        transform = gauge if frame == "moving" else None
        events[key] = birth_transfer_v311(before, after, GRID, transform, refs[t])
    return events


def audit_births_v311(rows, control_rows):
    """Reject incomplete designs and compare only matched, validated histories."""
    if stable_hash_v294(control_rows) != CONTROL_HASH:
        raise ValueError("v0.30.10 control rows changed")
    plans = {**CONTROL_PLANS, **PLANS}
    measurements, gates = _audit_pairs([*control_rows, *rows], CONTROL_JOBS + JOBS, plans,
                                        projection=projection_errors_v311)
    operators = {(r["case"], r["frame"]): r["operator"] for r in control_rows}
    gates["same_operators"] = all(r["operator"] == operators[r["case"], r["frame"]] for r in rows)
    for case, data in measurements.items():
        data["arrivals"] = _arrivals(case, rows)
        for name, arm in product(plans, ARMS):
            gates[f"{case}/{name}/{arm}:projection"] = _component_checks(data["endpoints"], name, arm)
        # An accuracy miss is an outcome. Failures of replay, rank, covariance
        # or time refinement invalidate comparisons, even with small errors.
        valid = all(ok for key, ok in gates.items() if not key.endswith(":references")
                    and ("/" not in key or key.startswith(case+"/")))
        data["effects"] = {job: _effects(cells) for job, cells in data["endpoints"].items()} if valid else None
    return measurements, gates


def report_v311(rows, control_rows):
    measurements, gates = audit_births_v311(rows, control_rows)
    plans = {name: dict(birth_times=[TIMES[i] for i in indices], slots=list(slots))
             for name, (indices, slots) in {**CONTROL_PLANS, **PLANS}.items()}
    return dict(schema=SCHEMA, runtime=dict(python=platform.python_version(), numpy=np.__version__,
                                           scipy=scipy.__version__),
                control_rows_hash=CONTROL_HASH, rows=rows, measurements=measurements, gates=gates,
                passed=all(gates.values()), plans=plans, packet_count=COUNT, fork_time=TIMES[FORK],
                substeps=list(LEVELS), times=list(TIMES), grid=dict(half_domain=GRID.L, spacing=GRID.h),
                sine=dict(half_domain=COMMON.L, spacing=COMMON.h, steps=REFERENCE_STEPS),
                contrasts={key: list(pair) for key, pair in CONTRASTS.items()},
                continuum_certified=False, dataset_certified=False, training_eligible=False)


def run_v311_campaign(control_rows, *, workers=2, trace_directory=None):
    if stable_hash_v294(control_rows) != CONTROL_HASH:
        raise ValueError("v0.30.10 control rows changed")
    rows = birth_rows_v311(workers=workers, trace_directory=trace_directory)
    return report_v311(rows, control_rows)
