"""Descriptive margin calibration on the two archived v0.30.14 forecast policies."""
from .v314_horizon import JOBS, LONG_FIRST, POLICIES
from .v315_margin import CUTOFF, screen_v315


def calibration_v315(rows314):
    """Count historical searches passing each cutoff, without rerunning trajectories.

    Input rows are already verified. Each frame, refinement and policy contributes
    a separate record, even when the states coincide. A catch means the screen
    includes a first choice overturned by the old 30-tick forecast.
    """
    if tuple((r["case"], r["frame"], r["timing"], r["substeps"]) for r in rows314) != JOBS:
        raise ValueError("incomplete or unordered v0.30.14 calibration rows")
    first, later, overturned = [], [], []
    records = {policy: [] for policy in POLICIES}
    for row in rows314:
        policy = row["timing"]
        for event in row["attempts"]:
            tick, attempt = event["tick"], event["attempt"]
            decision = screen_v315(policy, tick, attempt["trials"])
            gap = decision["gap"]
            changed = policy == LONG_FIRST and tick == 0 and decision["slots"][0] != attempt["selected"]
            records[policy].append((gap, changed))
            (first if tick == 0 else later).append(gap)
            if changed:
                overturned.append(gap)

    def bounds(values):
        return dict(count=len(values), min=min(values, default=None), max=max(values, default=None))

    sweep = []
    for cutoff in (.001, CUTOFF, .0015):
        by_policy = {}
        for policy, searches in records.items():
            by_policy[policy] = dict(searches=len(searches),
                                     screened=sum(g <= cutoff for g, _ in searches),
                                     caught=sum(changed for g, changed in searches if g <= cutoff),
                                     missed=sum(changed for g, changed in searches if g > cutoff))
        totals = {key: sum(p[key] for p in by_policy.values()) for key in ("screened", "caught", "missed")}
        sweep.append(dict(cutoff=cutoff, by_policy=by_policy, **totals))
    return dict(searches=len(first)+len(later), cutoff=CUTOFF, first=bounds(first),
                later=bounds(later), overturned_first=bounds(overturned), sweep=sweep)
