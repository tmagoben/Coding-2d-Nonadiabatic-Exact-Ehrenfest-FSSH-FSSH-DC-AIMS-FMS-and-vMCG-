"""Compare finite-horizon admission with both archived residual-clock policies."""
from itertools import product
import json
from pathlib import Path
import platform

import numpy as np
import scipy

from .analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from .molecular_midpoint_v302 import _state_from_payload
from .v308_basis import GRID
from .v308_reference import COMMON, REFERENCE_STEPS, Grid, _shape_kwargs, norm, sine_split
from .v308_spatial import FRAMES, physical_field_v308
from .v309_benchmark import LEVELS
from .v310_benchmark import _audit_pairs, _run_pairs
from .v310_matched import COUNT
from .v311_benchmark import _component_checks
from .v311_projection import projection_errors_v311
from .v312_clock import FORK, TIMES
from .v313_archive import V312_ROWS_HASH
from .v313_benchmark import _candidate_gauge_gap, _decision_summary, _matched
from .v313_candidates import SLOTS
from .v313_joint import EPSILON, INITIAL, PLANS
from .v314_archive import V313_ROWS_HASH, check_archive_v314
from .v314_horizon import (ACTION_TIE, HORIZON_TICKS, JOBS, LONG_FIRST, LONG_TICKS, POLICIES,
                           POLICY, SHORTLIST, duration_ticks_v314)
from .v314_receipts import compact_horizon_v314, horizon_history_v314, horizon_rows_v314
from .v314_sensitivity import SWEEP_JOBS, sensitivity_v314, sweep_job_v314, sweep_summary_v314

SCHEMA = "gnd-horizon-v0.30.14-dev"
BASES = ("original_residual", "joint")
PLANS_314 = {**{k: PLANS[k] for k in BASES}, **dict.fromkeys(POLICIES)}


def _match(group, plan):
    if plan is not None:
        return _matched(group, plan)
    histories = [horizon_history_v314(r) for r in group]
    return histories[0] is not None and all(h == histories[0] for h in histories)


def _paired_previews(left, right, gauge, *, schedule=None):
    """Compare predictions and physical fields even for discarded alternatives."""
    action_gap = field_gap = normalized_gap = 0.
    if schedule is None:
        schedule = {item["tick"]: (count, duration_ticks_v314(left["timing"], item["tick"]))
                    for count, item in enumerate(left["forecasts"], 2)}
    for a, b in zip(left["forecasts"], right["forecasts"], strict=True):
        count, ticks = schedule[a["tick"]]
        target = TIMES[a["tick"] + ticks]
        for x, y in zip(a["branches"], b["branches"], strict=True):
            gap = abs(x["action"]-y["action"])
            action_gap = max(action_gap, gap)
            normalized_gap = max(normalized_gap, gap*HORIZON_TICKS/ticks)
            p, q = (_state_from_payload(c["endpoint"]) for c in (x, y))
            if any(s.time_au != target or s.ngaussian != count for s in (p, q)):
                raise ValueError("preview endpoint has wrong time or packet count")
            delta = physical_field_v308(p, GRID.x, None) - physical_field_v308(q, GRID.x, gauge)
            field_gap = max(field_gap, norm(delta, GRID.h))
    return dict(action_gap=action_gap, per_five_ticks=normalized_gap, physical_gap=field_gap)


def _forecast_summary(row):
    decisions = _decision_summary(row)
    forecasts = row["forecasts"]
    decisions.update(
        preview_steps=sum(b["diagnostics"]["microsteps"] for item in forecasts for b in item["branches"]),
        instantaneous=[item["branches"][0]["slot"] for item in forecasts],
        action_margins=[abs(f["branches"][0]["action"]-f["branches"][1]["action"]) for f in forecasts],
        changed=sum(item["selected"] != item["branches"][0]["slot"] for item in forecasts))
    return decisions


def _reductions(result, policy):
    effects = {}
    for mesh, cells in result["endpoints"].items():
        effects[mesh] = {}
        target = cells[policy]["parent"]
        decisions = result["decisions"][mesh]
        comparisons = (*BASES, POLICY) if policy == LONG_FIRST else BASES
        for name in comparisons:
            base = cells[name]["parent"]
            metrics = {k: 1-target[k]/base[k] if base[k] else None for k in ("grid_error", "sine_error")}
            effects[mesh][name] = dict(metrics,
                same_times=decisions[name]["birth_times"] == decisions[policy]["birth_times"],
                same_slots=decisions[name]["slots"] == decisions[policy]["slots"],
                packet_time_change=decisions[policy]["packet_time"]-decisions[name]["packet_time"])
    return effects


def _refined_sine(case, lookup, result, *, cases=INITIAL, plans=PLANS_314, shapes=None):
    """Perturb only the reference. No change to propagation, ranking or clock."""
    n = max(LEVELS)
    key = f"fixed-{n}"
    fine = Grid(COMMON.L, COMMON.h/2)
    states = {name: _state_from_payload(lookup[case, "fixed", name, n]["arms"]["parent"]["state"])
              for name in plans}
    tests = []
    shape = _shape_kwargs(shapes, case)
    for grid in (COMMON, fine):
        reference = sine_split(grid, *cases[case], 2*REFERENCE_STEPS, **shape)
        errors = {k: norm(physical_field_v308(v, grid.x, None) - reference, grid.h)
                  for k, v in states.items()}
        changes = {k: errors[k] - result["endpoints"][key][k]["parent"]["sine_error"] for k in errors}
        tests.append(dict(nodes=len(grid.x), steps=2*REFERENCE_STEPS, errors=errors, changes=changes))
    return tests


def report_v314(rows, rows313, rows312, sweep_rows):
    """Use only archived physical rows. Reconstruct both references and all scores."""
    controls = check_archive_v314(rows313, rows312)
    control_jobs = list(product(INITIAL, FRAMES, BASES, LEVELS))
    jobs = list(JOBS) + control_jobs
    combined = rows + controls
    data, gates = _audit_pairs(combined, jobs, PLANS_314, projection=projection_errors_v311,
                               history_check=_match, arms=("parent",), cases=INITIAL)
    lookup = dict(zip(jobs, combined, strict=True))
    operators = {r["frame"]: r["operator"] for r in controls}
    gates["same_operators"] = all(r["operator"] == operators[r["frame"]] for r in combined)
    gauge = analytic_soc_fixture_v307()[3]
    for case, result in data.items():
        result.update(candidate_gauge_gaps={}, preview_gauge={}, decisions={}, relative_reductions=None)
        for name in PLANS_314:
            gaps = [_candidate_gauge_gap(lookup[case, "fixed", name, n], lookup[case, "moving", name, n])
                    for n in LEVELS]
            result["candidate_gauge_gaps"][name] = gaps
            gates[f"{case}/{name}:candidate_gauge"] = all(v is not None and v <= 1e-14 for v in gaps)
            gates[f"{case}/{name}/parent:projection"] = _component_checks(result["endpoints"], name, "parent")
        if not all(gates[f"{case}/{name}:matched_history"] for name in PLANS_314):
            continue
        result["refined_sine"] = _refined_sine(case, lookup, result)
        gates[f"{case}/refined_sine"] = all(e < 5e-4 for test in result["refined_sine"]
                                           for e in test["errors"].values())
        for name in POLICIES:
            pairs = [_paired_previews(lookup[case, "fixed", name, n], lookup[case, "moving", name, n], gauge)
                     for n in LEVELS]
            result["preview_gauge"][name] = pairs
            # The action is an integral. Compare at equal duration as well as
            # requiring the same two finalists and winner on every mesh.
            gates[f"{case}/{name}:preview_gauge"] = all(
                p["per_five_ticks"] <= 1e-14 and p["physical_gap"] < 1e-6 for p in pairs)
        consistent = matched = same_prefix = True
        for frame, n in product(FRAMES, LEVELS):
            decisions, states = {}, {}
            for name in PLANS_314:
                row = lookup[case, frame, name, n]
                d = _forecast_summary(row) if name in POLICIES else _decision_summary(row)
                key = (tuple(d["birth_times"]), tuple(d["slots"]))
                state = tuple(row[k] for k in ("fork", "arms", "diagnostics", "increments", "masks"))
                if states.setdefault(key, state) != state:
                    consistent = False
                decisions[name] = d
            # The first five ticks of each longer forecast must reproduce
            # the complete corresponding short forecast, even when it lost.
            short, long = [lookup[case, frame, name, n]["forecasts"][0]["branches"] for name in POLICIES]
            same_prefix &= all(x["slot"] == y["slot"] and x["defects"] == y["defects"][:len(x["defects"])]
                               for x, y in zip(short, long, strict=True))
            matched &= all(abs(d["packet_time"] - decisions["joint"]["packet_time"]) < 1e-14
                           for d in decisions.values())
            result["decisions"][f"{frame}-{n}"] = decisions
        gates[f"{case}/same_preview_prefix"] = same_prefix
        gates[f"{case}/identical_actions"] = consistent
        gates[f"{case}/matched_packet_time"] = matched
        if all(v for k, v in gates.items() if "/" not in k or k.startswith(case+"/")):
            result["relative_reductions"] = {p: _reductions(result, p) for p in POLICIES}
    sweep = None
    if all(gates[f"reverse/{p}:matched_history"] for p in POLICIES):
        sweep = sensitivity_v314(sweep_rows, rows)
    gates["reverse/sensitivity"] = sweep is not None and sweep["passed"]
    if not gates["reverse/sensitivity"]:
        data["reverse"]["relative_reductions"] = None
    return dict(schema=SCHEMA, rows=rows, measurements=data, gates=gates, passed=all(gates.values()),
                sensitivity=sweep,
                runtime=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                v312_rows_hash=V312_ROWS_HASH, v313_rows_hash=V313_ROWS_HASH, controls=list(BASES),
                packet_cap=COUNT, moving_shapes=1, fork_time=TIMES[FORK], threshold=EPSILON,
                initial={k: list(v) for k, v in INITIAL.items()}, times=list(TIMES), substeps=list(LEVELS),
                dictionary=list(SLOTS), shortlist=SHORTLIST, horizon_ticks=HORIZON_TICKS, action_tie=ACTION_TIE,
                exploratory_first_ticks=LONG_TICKS, primary=POLICY, exploratory=LONG_FIRST,
                grid=dict(half_domain=GRID.L, spacing=GRID.h),
                sine=dict(half_domain=COMMON.L, spacing=COMMON.h, steps=REFERENCE_STEPS),
                continuum_certified=False, training_eligible=False)


def run_v314_campaign(rows313, rows312, *, workers=2, trace_directory=None):
    check_archive_v314(rows313, rows312)
    rows = horizon_rows_v314(workers=workers, trace_directory=trace_directory)
    directory = None if trace_directory is None else Path(trace_directory) / "sensitivity"
    sweeps = _run_pairs(sweep_job_v314, SWEEP_JOBS, workers, directory)
    return report_v314(rows, rows313, rows312, sweeps)


def verify_traces_v314(report, directory):
    """Offline consistency check, without advancing any time steps."""
    if not report["passed"] or report["sensitivity"] is None:
        raise ValueError("failed horizon campaign")
    directory = Path(directory)
    for row, job in zip(report["rows"], JOBS, strict=True):
        path = directory / ("-".join(map(str, job)) + ".json")
        trace = json.loads(path.read_text())
        compact = compact_horizon_v314(trace)
        if any(row[k] != v for k, v in compact.items()):
            raise ValueError("trace differs from stored horizon row")
    for s in report["sensitivity"]["rows"]:
        path = directory / "sensitivity" / f"reverse-{s['frame']}-sweep-{s['substeps']}.json"
        checked = sweep_summary_v314(json.loads(path.read_text()))
        if any(s[k] != v for k, v in checked.items()):
            raise ValueError("trace differs from stored sensitivity curve")
    return len(JOBS)+len(SWEEP_JOBS)
