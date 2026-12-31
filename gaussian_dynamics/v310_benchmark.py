"""Replay and independent physical audit of the matched SOC factorial design."""
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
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
from .v308_reference import CASES, COMMON, REFERENCE_STEPS, T, _shape_kwargs, fd, norm, sine_split, triplet
from .v308_spatial import FRAMES, physical_field_v308
from .v309_benchmark import LEVELS, SHAPES, _diagnostics, _inspect_path
from .v309_moving import BIRTH_LIMIT, CFG, TIMES
from .v310_matched import (ARMS, COUNT, FORK, JOBS, SCHEDULES, SLOTS, matched_run_v310,
                           replay_matched_v310)

SCHEMA = "gnd-matched-soc-v0.30.10-dev"
IDS = [f"g{i:06d}" for i in range(COUNT)]


def _compact(trace, *, times=TIMES, fork_index=FORK, ticks_per_interval=1):
    """Bind both continuations to one state before discarding microsteps."""
    prefix, n = trace["prefix"], trace["substeps"] // ticks_per_interval
    first, fork = prefix[0], prefix[-1]
    if (first["after"]["time_au"] != times[0] or first["metadata"] != dict(
            packet_ids=IDS[:2], packet_ages=[0, 0], active_shape_mask=[True, False], next_packet_serial=2)
            or any(first["after"]["coefficients_real"][1] + first["after"]["coefficients_imag"][1])):
        raise ValueError("invalid initial embedding")
    steps = _inspect_path(first["after"], first["metadata"], prefix[1:], times[1:fork_index+1], n,
                          hold_shapes=True)
    births = []
    for cp in prefix:
        if "birth" in cp:
            b = cp["birth"]
            winner, = [t for t in b["trials"] if t["reason"] == "admitted"]
            if winner["slot"] != b["selected"]:
                raise ValueError("mismatched birth decision")
            births.append(dict(time=cp["after"]["time_au"], candidates=len(b["trials"]), winner=winner))
    arms = {}
    for arm, tail in trace["tails"].items():
        path = tail["path"]
        meta = dict(fork["metadata"], active_shape_mask=tail["initial_mask"])
        steps.extend(_inspect_path(fork["after"], meta, path, times[fork_index+1:], n, hold_shapes=True))
        arms[arm] = dict(mask=tail["initial_mask"], ids=path[-1]["metadata"]["packet_ids"],
                         state=path[-1]["after"])
    return dict(case=trace["case"], frame=trace["frame"], timing=trace["timing"], substeps=trace["substeps"],
                trace_fingerprint=trace["fingerprint"], operator=trace["operator"],
                births=births, masks=[cp["metadata"]["active_shape_mask"] for cp in prefix],
                fork=fork["after"], activation=fork["proposal"]["trials"][0],
                arms=arms, diagnostics=_diagnostics(steps))


def _job(job, directory):
    return _record_pair(job, directory, matched_run_v310, replay_matched_v310)


def _record_pair(job, directory, simulate, replay, *, compact=_compact):
    trace = simulate(*job)
    serialized = json.dumps(trace, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n"
    if directory is not None:
        (Path(directory) / ("-".join(map(str, job))+".json")).write_text(serialized)
    replay(json.loads(serialized))
    row = dict(compact(trace), replayed=True)
    row["fingerprint"] = stable_hash_v294(row)
    return row


def _lifecycle(row, *, plan=None, times=TIMES, fork_index=FORK, arms=ARMS):
    schedule, slots = plan if plan is not None else (SCHEDULES[row["timing"]], SLOTS)
    if ([b["time"] for b in row["births"]] != [times[i] for i in schedule]
            or row["masks"] != [[True] + [False]*sum(j <= i for j in schedule) for i in range(fork_index+1)]
            or set(row["arms"]) != set(arms)):
        return False
    for i, (birth, slot) in enumerate(zip(row["births"], slots, strict=True)):
        w = birth["winner"]
        if (birth["candidates"] != 12-i or w["slot"] != slot or w["reason"] != "admitted"
                or w["block_rank"] != 8 or w["rank"] != w["dimension"] or w["rank"] != 8*(i+2)+4
                or not 1 <= w["condition"] <= BIRTH_LIMIT or not 1 <= w["basis_condition"] < MAX_CONDITION
                or not 0 <= w["state_loss"] <= 1e-24 or abs(w["energy_jump_hartree"]) > 1e-12
                or w["predicted_gain"] < CFG.minimum_predicted_residual_reduction
                or not np.isclose(w["predicted_gain"], w["measured_gain"], atol=1e-14, rtol=1e-5)):
            return False
    trial = row["activation"]
    limits = CFG.inherited
    if trial["packet_id"] != IDS[1] or trial["packet_index"] != 1:
        return False
    if "child" in arms and (trial["activated"] is not True
            or trial["reason"] != "activation_gates_passed" or trial["trial_metric_rank"] != 8*COUNT+8
            or trial["coefficient_norm_squared"] < limits.newborn_activation_population
            or trial["projected_shape_rank"] != 4
            or not 1 <= trial["projected_shape_condition"] <= limits.maximum_activation_condition_number
            or not 0 <= trial["shape_velocity_amplification"] <= limits.maximum_activation_velocity_amplification):
        return False
    before = _state_from_payload(row["fork"])
    if (before.time_au != times[fork_index] or (before.ngaussian, before.ndim, before.nstate) != (COUNT, 1, 4)
            or not np.isclose(np.vdot(before.coefficients[1], before.coefficients[1]).real,
                              trial["coefficient_norm_squared"], atol=1e-15, rtol=1e-10)):
        return False
    for arm, tail in row["arms"].items():
        mask = [True, arm == "child"] + [False]*(COUNT-2)
        after = _state_from_payload(tail["state"])
        if (tail["ids"] != IDS or tail["mask"] != mask or after.time_au != T
                or (after.ngaussian, after.ndim, after.nstate) != (COUNT, 1, 4)):
            return False
        for i, active in enumerate(mask):
            moved = any(row["fork"][k][i] != tail["state"][k][i] for k in SHAPES)
            if moved != active or np.array_equal(before.coefficients[i], after.coefficients[i]):
                return False
    return True


def _solver(row, *, arms=ARMS):
    d = row["diagnostics"]
    intervals = FORK + len(arms)*(len(TIMES)-1-FORK)
    return (d["microsteps"] == intervals*row["substeps"]
            and 0 <= d["scaled_midpoint_residual"] <= 1
            and 1 <= d["midpoint_metric_condition"] <= 1e10
            and 0 <= d["midpoint_svd_residual"] <= 2e-8
            and 0 <= d["midpoint_null_rhs_relative"] <= 2e-8
            and 0 <= d["norm_drift"] < 2e-6 and 0 <= d["energy_hartree_drift"] < 1e-6)


def _contrasts(cells, key):
    """Signed changes in error. Negative favors the earlier or activated arm."""
    early, delayed = cells["early"], cells["delayed"]
    timing = {a: early[a][key] - delayed[a][key] for a in ARMS}
    activation = {s: cell["child"][key] - cell["parent"][key] for s, cell in cells.items()}
    return dict(early_minus_delayed=timing, child_minus_parent=activation,
                interaction=activation["early"]-activation["delayed"])


def audit_matched_v310(rows):
    """Reconstruct fixed-frame fields from endpoints, independent of the TDVP bridge."""
    plans = {key: (indices, SLOTS) for key, indices in SCHEDULES.items()}
    measurements, gates = _audit_pairs(rows, JOBS, plans)
    for case, result in measurements.items():
        result["contrasts"] = None
        if all(gates[f"{case}/{s}:matched_history"] for s in SCHEDULES):
            result["contrasts"] = {job: {k: _contrasts(cells, k) for k in ("grid_error", "sine_error")}
                                   for job, cells in result["endpoints"].items()}
    return measurements, gates


def _fixed_history(group, plan):
    return all(_lifecycle(r, plan=plan) for r in group)


def _audit_pairs(rows, jobs, plans, *, projection=None, history_check=_fixed_history, arms=ARMS,
                 cases=CASES, shapes=None):
    """Use identical physical oracles and numerical limits for every paired study."""
    if [(r["case"], r["frame"], r["timing"], r["substeps"]) for r in rows] != list(jobs):
        raise ValueError("incomplete or unordered matched campaign")
    if not all(map(_sealed, rows)):
        raise ValueError("matched SOC receipt integrity error")
    gates = dict(full_replay=all(r["replayed"] is True for r in rows), solver=all(_solver(r, arms=arms) for r in rows))
    gauge = analytic_soc_fixture_v307()[3]
    measurements = {}
    for case, (q, p) in cases.items():
        shape = _shape_kwargs(shapes, case)
        exact = fd(GRID, q, p, **shape)
        sine = sine_split(COMMON, q, p, REFERENCE_STEPS, **shape)
        fields, endpoints, checks = {}, {}, {}
        for row in rows:
            if row["case"] != case:
                continue
            frame, n, timing = row["frame"], row["substeps"], row["timing"]
            transform = gauge if frame == "moving" else None
            cells = endpoints.setdefault(f"{frame}-{n}", {})
            cells[timing] = {}
            for arm in arms:
                state = _state_from_payload(row["arms"][arm]["state"])
                f = physical_field_v308(state, GRID.x, transform)
                g = physical_field_v308(state, COMMON.x, transform)
                fields[timing, arm, frame, n] = f
                cells[timing][arm] = dict(grid_error=norm(f-exact, GRID.h), sine_error=norm(g-sine, COMMON.h),
                                          triplet_error=abs(triplet(f, GRID.h)-triplet(exact, GRID.h)),
                                          norm_squared=norm(f, GRID.h)**2)
                if projection is not None:
                    cells[timing][arm]["components"] = {
                        "grid": projection(state, GRID, transform, exact),
                        "sine": projection(state, COMMON, transform, sine),
                    }
        for timing, plan in plans.items():
            group = [r for r in rows if r["case"] == case and r["timing"] == timing]
            matched = history_check(group, plan)
            gates[f"{case}/{timing}:matched_history"] = matched
            for arm in arms:
                key = f"{case}/{timing}/{arm}"
                values = [c[timing][arm] for c in endpoints.values()]
                gates[key+":references"] = all(
                    v["grid_error"] < 5e-4 and v["sine_error"] < 5e-4
                    and v["triplet_error"] < 1e-5 and abs(v["norm_squared"]-1) < 2e-6 for v in values)
                distances = [norm(fields[timing, arm, "fixed", n]-fields[timing, arm, "moving", n], GRID.h)
                             for n in LEVELS]
                gates[key+":physical_gauge"] = max(distances) < 1e-6
                differences, orders = {}, {}
                for frame in FRAMES:
                    path = [fields[timing, arm, frame, n] for n in LEVELS]
                    a, b = [norm(x-y, GRID.h) for x, y in zip(path, path[1:])]
                    differences[frame] = [a, b]
                    orders[frame] = float(np.log2(a/b)) if matched and min(a, b) > 0 else None
                gates[key+":time_refinement"] = (
                    matched and max(map(max, differences.values())) < 2e-6
                    and all(v is not None and 1.8 < v < 2.2 for v in orders.values()))
                checks[f"{timing}/{arm}"] = dict(gauge_errors=distances, timestep_differences=differences,
                                                 observed_orders=orders)
        measurements[case] = dict(endpoints=endpoints, checks=checks)
    return measurements, {k: bool(v) for k, v in gates.items()}


def report_v310(rows):
    measurements, gates = audit_matched_v310(rows)
    return dict(schema=SCHEMA, rows=rows, measurements=measurements, gates=gates, passed=all(gates.values()),
                runtime=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                grid=dict(half_domain=GRID.L, spacing=GRID.h), times=list(TIMES), fork_time=TIMES[FORK],
                substeps=list(LEVELS), packet_count=COUNT, slots=list(SLOTS), birth_condition_limit=BIRTH_LIMIT,
                continuum_certified=False, dataset_certified=False, training_eligible=False)


def run_v310_campaign(*, workers=2, trace_directory=None):
    return report_v310(_run_pairs(_job, JOBS, workers, trace_directory))


def _run_pairs(job, jobs, workers, trace_directory):
    if type(workers) is not int or workers < 1:
        raise ValueError("workers must be a positive integer")
    if trace_directory is not None:
        directory = Path(trace_directory)
        directory.mkdir(parents=True, exist_ok=True)
        if any(directory.iterdir()):
            raise ValueError("use a new or empty trace directory")
    task = partial(job, directory=trace_directory)
    if workers == 1:
        rows = list(map(task, jobs))
    else:
        with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as pool:
            rows = list(pool.map(task, jobs))
    return rows
