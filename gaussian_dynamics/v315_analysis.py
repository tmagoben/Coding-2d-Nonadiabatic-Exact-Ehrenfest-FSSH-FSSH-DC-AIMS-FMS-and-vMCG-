"""Separate preview effort from live work and diagnose skipped first reversals."""
from .v312_clock import TICKS
from .v313_benchmark import _decision_summary
from .v313_joint import INITIAL
from .v314_horizon import ACTION_TIE, HORIZON_TICKS, LONG_FIRST, LONG_TICKS, POLICY
from .v314_receipts import action_v314
from .v315_margin import ARMS, BASES, CASES, HOLDOUTS, SELECTIVE, screen_v315
from .v315_receipts import decisions_v315


def decision_summary_v315(row, *, screen=screen_v315):
    decisions = decisions_v315(row, screen=screen)
    forecasts = row.get("forecasts", [])
    preview = sum(len(b["defects"]) for f in forecasts for b in f["branches"])
    live = row["diagnostics"]["microsteps"]
    return dict(_decision_summary(row), screens=decisions, live_steps=live,
                preview_steps=preview, total_steps=live+preview, forecast_count=len(forecasts),
                overrides=sum(d["ticks"] > 0 and d["selected"] != d["slots"][0] for d in decisions))


def work_v315(data, *, inherited=INITIAL, held_out=HOLDOUTS, cases=CASES, arms=ARMS):
    """Pool like-for-like campaigns, counting each path once before replay."""
    groups = {}
    for group, launches in (("inherited", inherited), ("new", held_out), ("all", cases)):
        totals = {}
        for name in arms:
            paths = [cell[name] for case in launches for cell in data[case]["decisions"].values()]
            totals[name] = dict(paths=len(paths), births=sum(len(p["screens"]) for p in paths),
                                **{k: sum(p[k] for p in paths) for k in (
                                    "forecast_count", "overrides", "live_steps", "preview_steps", "total_steps")})
        groups[group] = totals
    return groups


def reductions_v315(result, *, primary=SELECTIVE, bases=BASES):
    changes = {}
    for mesh, cells in result["endpoints"].items():
        changes[mesh] = {}
        target = cells[primary]["parent"]
        decisions = result["decisions"][mesh]
        after = decisions[primary]
        for name in bases:
            before, base = decisions[name], cells[name]["parent"]
            metrics = {k: 1-target[k]/base[k] if base[k] else None for k in ("grid_error", "sine_error")}
            changes[mesh][name] = dict(metrics,
                same_times=before["birth_times"] == after["birth_times"],
                same_slots=before["slots"] == after["slots"],
                packet_time_change=after["packet_time"]-before["packet_time"],
                total_step_reduction=1-after["total_steps"]/before["total_steps"])
    return changes


def _first_trials(row):
    """Compare the full search before selection, including all vetoed slots."""
    return [dict(t, reason="not_selected") if t["reason"] == "admitted" else t
            for t in row["attempts"][0]["attempt"]["trials"]]


def first_comparison_v315(rows):
    """Use only the common initial search. Later decisions may have different parents."""
    short, long = (rows[name]["forecasts"][0] for name in (POLICY, LONG_FIRST))
    selective = rows[SELECTIVE]
    first = decisions_v315(selective)[0]
    trials = _first_trials(selective)
    matched = all(_first_trials(row) == trials for row in rows.values())
    matched &= all(x["slot"] == y["slot"] and x["defects"] == y["defects"][:len(x["defects"])]
                   for x, y in zip(short["branches"], long["branches"], strict=True))
    if first["ticks"]:
        matched &= selective["forecasts"][0] == long

    # Use every cumulative horizon on the control trajectory. Never feed the
    # control's samples or the reference errors back into selective spawning.
    n = selective["substeps"]
    gaps, switches, previous = [], [], False
    for tick in range(1, LONG_TICKS+1):
        stop = tick*(n//TICKS)
        a, b = (action_v314(0, n, branch["defects"][:stop], tick) for branch in long["branches"])
        gaps.append(a-b)
        changed = a > b + ACTION_TIE*(tick/HORIZON_TICKS)
        if changed != previous:
            switches.append(tick)
        previous = changed
    overturned = long["selected"] != first["slots"][0]
    return dict(consistent=matched and previous == overturned, gap=first["gap"],
                forecasted=bool(first["ticks"]), long_overturned=overturned,
                missed=overturned and not first["ticks"], switches=switches,
                leader_minus_runner_action=gaps)
