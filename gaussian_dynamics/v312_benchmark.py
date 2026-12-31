"""Reconstruct residual crossings and rescore seven- and eight-packet SOC controls."""
from itertools import product
import math
import platform

import numpy as np
import scipy

from .v308_basis import GRID
from .v308_reference import COMMON, REFERENCE_STEPS, T
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v310_benchmark import _audit_pairs, _lifecycle
from .v310_matched import ARMS, COUNT
from .v311_benchmark import _component_checks
from .v311_births import CLOSER
from .v311_projection import projection_errors_v311
from .v312_clock import (FIXED_TICKS, FORK, JOBS, ORIGINAL, ORIGINAL_JOBS, ORIGINAL_POLICIES,
                         POLICIES, THRESHOLDS, TIMES, clock_rows_v312)
from .v312_controls import V309_ROWS_HASH, V311_ROWS_HASH, check_controls_v312, control_scores_v312

SCHEMA = "gnd-residual-clock-v0.30.12-dev"


def _clock_history(group, threshold):
    """Independently infer all admissions from the recorded integrals.

    Reject a firing-time or veto change across gauges or meshes. The actual
    history is never supplied to the propagator as an input schedule.
    """
    history = None
    for row in group:
        historical = row["timing"] in ORIGINAL_POLICIES
        increments, vetoes = row["increments"], row["vetoes"]
        if (row["epsilon"] != threshold or len(increments) != FORK
                or any(type(v) not in (int, float) or not math.isfinite(v) or v < 0 for v in increments)
                or any(type(i) is not int for i in vetoes)):
            return False
        ticks, blocked, eta = [0], [], 0.
        for i, delta in enumerate(increments, 1):
            eta += delta
            if len(ticks) == COUNT-1 or i == FORK:
                break
            due = (i in FIXED_TICKS[row["timing"]]) if threshold is None else (eta > threshold)
            if due:
                if i in vetoes:
                    blocked.append(i)
                else:
                    ticks.append(i)
                    eta = 0.
        if len(ticks) != COUNT-1 or blocked != vetoes:
            return False
        if not _lifecycle(row, plan=(ticks, ORIGINAL if historical else CLOSER),
                          times=TIMES, fork_index=FORK, arms=("parent",) if historical else ARMS):
            return False
        if historical:
            # This comparison holds the parent mask fixed. Verify the observed
            # reason why adding the first child was inadmissible as well.
            trial = row["activation"]
            if (trial["activated"] is not False or trial["reason"] != "incomplete_active_metric"
                    or not 0 < trial["trial_metric_rank"] < 8*COUNT+8):
                return False
        if history is not None and history != (ticks, blocked):
            return False
        history = ticks, blocked
    return history is not None


def _exposure(row):
    # Exact integral of piecewise-constant N(t). One parent plus admitted children.
    return T + math.fsum(T-b["time"] for b in row["births"])


def _summary(row):
    arrivals = [b["time"] for b in row["births"]]
    # Compare the threshold with the pre-reset accumulator at every eligible
    # decision, including ticks that did not trigger a search.
    margins, eta = [], 0.
    if row["epsilon"] is not None:
        for i, delta in enumerate(row["increments"], 1):
            eta += delta
            margins.append(abs(eta-row["epsilon"]))
            if TIMES[i] == arrivals[-1]:
                break
            if TIMES[i] in arrivals:
                eta = 0.
    return dict(birth_times=arrivals, packet_time=_exposure(row),
                min_threshold_margin=min(margins, default=None),
                prefix_defect=math.fsum(row["increments"]), vetoes=row["vetoes"])


def _contrasts(cells, controls):
    """Positive relative reduction favors the new trajectory. Never invent an eight-child arm."""
    result = {}
    for policy in (*THRESHOLDS, *ORIGINAL_POLICIES):
        result[policy] = {}
        for arm, values in cells[policy].items():
            baselines = {name: target[arm] for name, target in controls.items() if name != "eight"}
            if policy == "original_residual":
                baselines["original_fixed"] = cells["original_fixed"][arm]
                baselines["original_uniform"] = cells["original_uniform"][arm]
            elif policy in THRESHOLDS:
                baselines["uniform"] = cells["uniform"][arm]
            baselines["eight_parent"] = controls["eight"]["parent"]
            result[policy][arm] = {
                name: {ref: 1.-values[ref]/baseline[ref] for ref in ("grid_error", "sine_error")}
                for name, baseline in baselines.items()
            }
    return result


def audit_clock_v312(rows, v309_rows, v311_rows):
    """Recompute endpoints before comparing with the archived physical fields."""
    controls = control_scores_v312(v309_rows, v311_rows)
    plans = {**THRESHOLDS, "uniform": None}
    data, gates = _audit_pairs(rows[:len(JOBS)], JOBS, plans, projection=projection_errors_v311,
                               history_check=_clock_history)
    original, extra = _audit_pairs(rows[len(JOBS):], ORIGINAL_JOBS, ORIGINAL_POLICIES,
                                   projection=projection_errors_v311, history_check=_clock_history,
                                   arms=("parent",))
    for key, ok in extra.items():
        gates[key] = gates.get(key, True) and ok
    operators = {(r["case"], r["frame"]): r["operator"] for r in v311_rows}
    gates["same_operators"] = all(r["operator"] == operators[r["case"], r["frame"]]
                                  for r in [*rows, *v309_rows])
    gates["original_sequence"] = all(
        [b["winner"]["slot"] for b in r["births"]] == [*ORIGINAL, "momentum:-2"]
        and [b["time"] for b in r["births"][:-1]] == [0., *(TIMES[i] for i in FIXED_TICKS["original_fixed"])]
        for r in v309_rows if r["policy"] == "early")
    for case, result in data.items():
        result["checks"].update(original[case]["checks"])
        for mesh, cells in result["endpoints"].items():
            cells.update(original[case]["endpoints"][mesh])
        arms = [*product(POLICIES, ARMS), *product(ORIGINAL_POLICIES, ("parent",))]
        for policy, arm in arms:
            gates[f"{case}/{policy}/{arm}:projection"] = _component_checks(result["endpoints"], policy, arm)
        by_mesh = {(r["frame"], r["substeps"], r["timing"]): r for r in rows if r["case"] == case}
        result["clocks"], result["controls"] = {}, {}
        archived = [r for r in v309_rows if r["case"] == case and r["policy"] == "early"]
        archived.extend(r for r in v311_rows if r["case"] == case)
        result["control_packet_time"] = {
            r.get("timing", "eight"): _exposure(r) for r in archived if r["frame"] == "fixed"
            and r["substeps"] == LEVELS[-1]}
        for frame, n in product(FRAMES, LEVELS):
            mesh = f"{frame}-{n}"
            result["clocks"][mesh] = {p: _summary(by_mesh[frame, n, p]) for p in (*POLICIES, *ORIGINAL_POLICIES)}
            result["controls"][mesh] = controls[case, frame, n]
        gates[f"{case}:matched_packet_time"] = all(
            abs(c["adaptive"]["packet_time"]-c["uniform"]["packet_time"]) < 1e-14
            for c in result["clocks"].values())
        gates[f"{case}:original_packet_time"] = all(
            abs(c["original_residual"]["packet_time"]-c["original_uniform"]["packet_time"]) < 1e-14
            for c in result["clocks"].values())
        valid = all(ok for key, ok in gates.items() if not key.endswith(":references")
                    and (":" not in key or key.startswith((case+"/", case+":"))))
        result["relative_reductions"] = None
        if valid:
            result["relative_reductions"] = {
                mesh: _contrasts(cells, result["controls"][mesh]) for mesh, cells in result["endpoints"].items()
            }
    return data, gates


def report_v312(rows, v309_rows, v311_rows):
    measurements, gates = audit_clock_v312(rows, v309_rows, v311_rows)
    return dict(schema=SCHEMA, rows=rows, measurements=measurements, gates=gates, passed=all(gates.values()),
                runtime=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                control_hashes=dict(v309=V309_ROWS_HASH, v311=V311_ROWS_HASH),
                packet_cap=COUNT, slots=list(CLOSER), fork_time=TIMES[FORK], times=list(TIMES),
                thresholds={**THRESHOLDS, "original_residual": ORIGINAL_POLICIES["original_residual"]},
                fixed_ticks={k: list(v) for k, v in FIXED_TICKS.items()},
                original_slots=list(ORIGINAL), substeps=list(LEVELS),
                grid=dict(half_domain=GRID.L, spacing=GRID.h),
                sine=dict(half_domain=COMMON.L, spacing=COMMON.h, steps=REFERENCE_STEPS),
                continuum_certified=False, dataset_certified=False, training_eligible=False)


def run_v312_campaign(v309_rows, v311_rows, *, workers=2, trace_directory=None):
    check_controls_v312(v309_rows, v311_rows)
    rows = clock_rows_v312(workers=workers, trace_directory=trace_directory)
    return report_v312(rows, v309_rows, v311_rows)
