"""Full replay, numerical diagnostics and independent endpoint scoring for v0.30.9."""
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import product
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
from .v308_basis import ACTION_ERROR, GRID, STATE_LOSS
from .v308_reference import CASES, COMMON, REFERENCE_STEPS, T, fd, norm, sine_split, triplet
from .v308_spatial import FRAMES, physical_field_v308
from .v309_moving import (BIRTH_LIMIT, CFG, FORK, POLICIES, TIMES, moving_run_v309,
                          replay_moving_v309)

SCHEMA = "gnd-moving-soc-budget-v0.30.9-dev"
LEVELS = (5, 10, 20)
JOBS = tuple(product(CASES, FRAMES, POLICIES, LEVELS))
SHAPES = ("q", "p", "width_matrices", "chirp_matrices")


def _inspect_path(initial, meta, checkpoints, times, substeps, *, hold_shapes=False):
    """Verify state continuity, shape masks and rank before discarding microsteps."""
    steps = []
    for cp, time in zip(checkpoints, times, strict=True):
        target = cp["after"]
        if target["time_au"] != time or len(cp["propagations"]) != substeps:
            raise ValueError("checkpoint mesh mismatch")
        mask = meta["active_shape_mask"]
        dim = 8*len(mask) + 4*sum(mask)
        previous = initial
        for step, t in zip(cp["propagations"], np.linspace(initial["time_au"], time, substeps+1)[1:]):
            if (step["before"] != previous or step["after"]["time_au"] != t
                    or step["active_shape_mask"] != mask or not step["require_full_rank"]
                    or step["midpoint_metric_rank"] != dim or len(step["active_parameter_indices"]) != dim):
                raise ValueError("noncontiguous propagation or incomplete metric")
            previous = step["after"]
            steps.append(step)
        if any(initial[key][i] != previous[key][i] for key in SHAPES
               for i, active in enumerate(mask) if not active):
            raise ValueError("dormant shape moved")
        activation = cp["proposal" if hold_shapes else "activation"]
        if (activation["mask_before"] != mask or not activation["require_full_rank"]
                or activation["state_fingerprint"] != stable_hash_v294(previous)):
            raise ValueError("unbound activation")
        after_mask = mask if hold_shapes else activation["mask_after"]
        expected = dict(meta, active_shape_mask=after_mask,
                        packet_ages=[a+1 for a in meta["packet_ages"]])
        if cp.get("birth", {}).get("selected"):
            serial = meta["next_packet_serial"]
            expected = dict(packet_ids=[*meta["packet_ids"], f"g{serial:06d}"],
                            active_shape_mask=[*after_mask, False],
                            packet_ages=[*expected["packet_ages"], 0], next_packet_serial=serial+1)
            if (any(target[k][:-1] != previous[k] for k in (*SHAPES, "coefficients_real", "coefficients_imag"))
                    or any(target["coefficients_real"][-1] + target["coefficients_imag"][-1])):
                raise ValueError("birth was not an unseeded inclusion")
        elif target != previous:
            raise ValueError("state changed outside birth")
        if cp["metadata"] != expected:
            raise ValueError("packet metadata mismatch")
        initial, meta = target, expected
    return steps


def _diagnostics(steps):
    start = steps[0]["before_observables"]
    result = dict(microsteps=len(steps))
    for key in ("scaled_midpoint_residual", "midpoint_metric_condition", "midpoint_svd_residual",
                "midpoint_null_rhs_relative"):
        result[key] = max(s[key] for s in steps)
    for key in ("norm", "energy_hartree"):
        result[key+"_drift"] = max(abs(s["after_observables"][key]-start[key]) for s in steps)
    return result


def _compact(trace):
    first, *rest = trace["prefix"]
    steps = _inspect_path(first["after"], first["metadata"], rest, TIMES[1:FORK+1], trace["substeps"])
    fork = rest[-1]
    prune = trace["pruning"]
    if prune and (prune["before"] != fork["after"] or prune["before_metadata"] != fork["metadata"]):
        raise ValueError("unmatched pruning fork")
    tails = {}
    for name, path in trace["tails"].items():
        start, meta = ((prune["after"], prune["after_metadata"]) if name == "guarded"
                       else (fork["after"], fork["metadata"]))
        steps.extend(_inspect_path(start, meta, path, TIMES[FORK+1:], trace["substeps"]))
        tails[name] = dict(state=path[-1]["after"], ids=path[-1]["metadata"]["packet_ids"],
                           masks=[cp["metadata"]["active_shape_mask"] for cp in path])
    births = []
    for cp in trace["prefix"]:
        if "birth" not in cp:
            continue
        attempt = cp["birth"]
        winners = [t for t in attempt["trials"] if t["reason"] == "admitted"]
        if [t["slot"] for t in winners] != ([attempt["selected"]] if attempt["selected"] else []):
            raise ValueError("birth winner mismatch")
        event = dict(time=cp["after"]["time_au"], candidates=len(attempt["trials"]),
                     winner=winners[0] if winners else None)
        if not winners:
            event["blocked"] = attempt["trials"]
        births.append(event)
    row = dict(case=trace["case"], frame=trace["frame"], policy=trace["policy"],
               substeps=trace["substeps"], trace_fingerprint=trace["fingerprint"],
               operator=trace["operator"], diagnostics=_diagnostics(steps),
               births=births, masks=[cp["metadata"]["active_shape_mask"] for cp in trace["prefix"]],
               removed=prune["removed_packet_id"] if prune else None,
               trials=prune["trials"] if prune else [], tails=tails)
    return row


def _job(job, directory):
    trace = moving_run_v309(*job)
    serialized = json.dumps(trace, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n"
    if directory is not None:
        (Path(directory) / ("-".join(map(str, job))+".json")).write_text(serialized)
    replay_moving_v309(json.loads(serialized))
    row = dict(_compact(trace), replayed=True)
    row["fingerprint"] = stable_hash_v294(row)
    return row


def _history(row):
    return ([(b["time"], b["winner"]["slot"] if b["winner"] else None) for b in row["births"]],
            row["masks"], row["removed"], [(t["packet_id"], t["reason"]) for t in row["trials"]],
            {k: (v["ids"], v["masks"]) for k, v in row["tails"].items()})


def _valid_lifecycle(row):
    policy = row["policy"]
    count = {"two": 2, "early": 8, "delayed": 7}[policy]
    schedule = {"two": [0.], "early": list(TIMES[:7]), "delayed": [0., *TIMES[8:FORK]]}[policy]
    if [b["time"] for b in row["births"]] != schedule or len(row["masks"]) != FORK+1:
        return False
    used = set()
    for i, time in enumerate(TIMES[:FORK+1]):
        birth = next((b for b in row["births"] if b["time"] == time), None)
        active = 1 + int(policy != "early" and time >= .035)
        if birth:
            w = birth["winner"]
            if birth["candidates"] != 12-len(used):
                return False
            if w:
                if w["slot"] in used:
                    return False
                used.add(w["slot"])
                if (w["reason"] != "admitted" or w["block_rank"] != 8
                        or w["rank"] != w["dimension"] or w["rank"] != 8*(1+len(used))+4*active
                        or not 1 <= w["condition"] <= BIRTH_LIMIT or not 0 <= w["state_loss"] <= 1e-24
                        or abs(w["energy_jump_hartree"]) > 1e-12
                        or w["predicted_gain"] < CFG.minimum_predicted_residual_reduction
                        or not np.isclose(w["predicted_gain"], w["measured_gain"], rtol=1e-5, atol=1e-14)):
                    return False
            else:
                blocked = birth.get("blocked", [])
                if (policy != "delayed" or time != .065 or len(blocked) != birth["candidates"]
                        or any(t["reason"] != "metric_rejected" or t["dimension"] != 72
                               or not (t["rank"] < t["dimension"] or t["condition"] > BIRTH_LIMIT)
                               for t in blocked)):
                    return False
        if row["masks"][i] != [True]*active + [False]*(1+len(used)-active):
            return False
    if len(used)+1 != count:
        return False
    ids = [f"g{i:06d}" for i in range(count)]
    if policy == "two":
        if row["removed"] or row["trials"] or set(row["tails"]) != {"keep"}:
            return False
    else:
        if set(row["tails"]) != {"keep", "guarded"} or [t["packet_id"] for t in row["trials"]] != ids[1:]:
            return False
        eligible = []
        for t in row["trials"]:
            if (not 0 <= t["state_loss"] <= STATE_LOSS
                    or abs(t["energy_jump_hartree"]) > CFG.inherited.maximum_event_energy_jump_hartree
                    or t["action_error"] is None or t["action_error"] < 0):
                return False
            if t["action_error"] <= ACTION_ERROR:
                eligible.append(t)
            elif t["reason"] != "action_rejected":
                return False
        if not eligible or (policy == "delayed" and row["trials"][0]["reason"] != "action_rejected"):
            return False
        best = min(t["action_error"] for t in eligible)
        winner = next(t for t in eligible if t["action_error"] <= best+1e-12)
        if (winner["packet_id"] != row["removed"]
                or any(t["reason"] != ("admitted" if t == winner else "not_selected") for t in eligible)):
            return False
    for name, tail in row["tails"].items():
        keep = [i for i, key in enumerate(ids) if name == "keep" or key != row["removed"]]
        mask = [row["masks"][-1][i] for i in keep]
        state = _state_from_payload(tail["state"])
        if (tail["ids"] != [ids[i] for i in keep] or tail["masks"] != [mask]*(len(TIMES)-FORK-1)
                or state.time_au != T or state.ngaussian != len(keep)
                or (state.ndim, state.nstate) != (1, 4)):
            return False
        q0 = CASES[row["case"]][0]
        if (abs(state.q[0, 0]-q0) < 1e-6
                or (state.q[1, 0] == q0) != (policy == "early")):
            return False
    return True


def _solver(row):
    d = row["diagnostics"]
    return (d["microsteps"] == row["substeps"]*(16 if row["policy"] == "two" else 18)
            and 0 <= d["scaled_midpoint_residual"] <= 1
            and 1 <= d["midpoint_metric_condition"] <= 1e10
            and 0 <= d["midpoint_svd_residual"] <= 2e-8
            and 0 <= d["midpoint_null_rhs_relative"] <= 2e-8
            and 0 <= d["norm_drift"] < 2e-6 and 0 <= d["energy_hartree_drift"] < 1e-6)


def audit_moving_v309(rows):
    """Reconstruct endpoint spinors independently of the propagation bridge."""
    if [(r["case"], r["frame"], r["policy"], r["substeps"]) for r in rows] != list(JOBS):
        raise ValueError("incomplete or unordered moving campaign")
    if not all(_sealed(r) for r in rows):
        raise ValueError("moving receipt integrity error")
    gates = dict(full_replay=all(r["replayed"] is True for r in rows),
                 lifecycle=all(map(_valid_lifecycle, rows)), solver=all(map(_solver, rows)))
    gauge = analytic_soc_fixture_v307()[3]
    measurements = {}
    for case, (q, p) in CASES.items():
        exact = fd(GRID, q, p)
        common = sine_split(COMMON, q, p, REFERENCE_STEPS)
        metrics = {}
        for policy in POLICIES:
            group = [r for r in rows if (r["case"], r["policy"]) == (case, policy)]
            matched = all(_history(r) == _history(group[0]) for r in group)
            key = f"{case}/{policy}"
            gates[key + ":matched_history"] = matched
            fields, observations = {}, {}
            for r in group:
                frame, n = r["frame"], r["substeps"]
                transform = gauge if frame == "moving" else None
                values = {}
                for name, tail in r["tails"].items():
                    state = _state_from_payload(tail["state"])
                    field = physical_field_v308(state, GRID.x, transform)
                    fields[frame, n, name] = field
                    values[name] = dict(
                        grid_error=norm(field-exact, GRID.h),
                        sine_error=norm(physical_field_v308(state, COMMON.x, transform)-common, COMMON.h),
                        triplet_error=abs(triplet(field, GRID.h)-triplet(exact, GRID.h)),
                        norm_squared=norm(field, GRID.h)**2,
                    )
                if "guarded" in values:
                    values["pruning_distance"] = norm(fields[frame, n, "guarded"]-fields[frame, n, "keep"], GRID.h)
                observations[f"{frame}-{n}"] = values
            names = ("keep",) if policy == "two" else ("keep", "guarded")
            gauge_errors = {k: [norm(fields["fixed", n, k]-fields["moving", n, k], GRID.h)
                                for n in LEVELS] for k in names}
            differences = {}
            for frame, name in product(FRAMES, names):
                fields_n = [fields[frame, n, name] for n in LEVELS]
                differences[f"{frame}-{name}"] = [norm(a-b, GRID.h) for a, b in zip(fields_n, fields_n[1:])]
            orders = {k: float(np.log2(a/b)) if matched and min(a, b) > 0 else None
                      for k, (a, b) in differences.items()}
            metrics[policy] = dict(endpoints=observations, gauge_errors=gauge_errors,
                                   timestep_differences=differences, observed_orders=orders)
            gates[key + ":physical_gauge"] = max(map(max, gauge_errors.values())) < 1e-6
            gates[key + ":time_refinement"] = (matched and max(map(max, differences.values())) < 2e-6
                and all(v is not None and 1.8 < v < 2.2 for v in orders.values()))
            gates[key + ":references"] = all(
                o[k]["grid_error"] < 5e-4 and o[k]["sine_error"] < 5e-4
                and o[k]["triplet_error"] < 1e-5 and abs(o[k]["norm_squared"]-1) < 2e-6
                for o in observations.values() for k in names)
            if policy != "two":
                gates[key + ":pruning_distance"] = max(o["pruning_distance"] for o in observations.values()) < 1e-5
        gates[case + ":early_improvement"] = all(
            early[k][ref] < metrics["two"]["endpoints"][job]["keep"][ref]
            for job, early in metrics["early"]["endpoints"].items()
            for k in ("keep", "guarded") for ref in ("grid_error", "sine_error"))
        measurements[case] = metrics
    return measurements, {k: bool(v) for k, v in gates.items()}


def report_v309(rows):
    measurements, gates = audit_moving_v309(rows)
    return dict(schema=SCHEMA, rows=rows, measurements=measurements, gates=gates, passed=all(gates.values()),
                runtime=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                grid=dict(half_domain=GRID.L, spacing=GRID.h), times=list(TIMES), fork_time=TIMES[FORK],
                substeps=list(LEVELS), birth_condition_limit=BIRTH_LIMIT, action_limit=ACTION_ERROR,
                continuum_certified=False, dataset_certified=False, training_eligible=False)


def run_v309_campaign(*, workers=2, trace_directory=None):
    if type(workers) is not int or workers < 1:
        raise ValueError("workers must be a positive integer")
    if trace_directory is not None:
        directory = Path(trace_directory)
        directory.mkdir(parents=True, exist_ok=True)
        if any(directory.iterdir()):
            raise ValueError("use a new or empty trace directory")
    task = partial(_job, directory=trace_directory)
    if workers == 1:
        rows = list(map(task, JOBS))
    else:
        with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as pool:
            rows = list(pool.map(task, JOBS))
    return report_v309(rows)
