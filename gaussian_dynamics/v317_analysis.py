"""Separate prediction failures, clock changes and physical errors."""
from itertools import product
import math

from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS
from .v310_matched import COUNT
from .v312_clock import TIMES, TICKS
from .v314_horizon import ACTION_TIE, HORIZON_TICKS, LONG_TICKS, SHORTLIST
from .v314_receipts import action_v314
from .v315_analysis import _first_trials
from .v315_benchmark import _exact_state
from .v316_precision import equivalent_state, field_gap, trials_match
from .v317_seed import ARMS, FIRST, HOLDOUTS, INHERITED, LOCK, SEED


def first_search_v317(rows):
    """Compare every trial before selection, then diagnose the discarded forecast."""
    seed, original = rows[SEED], rows[FIRST]
    search = _first_trials(seed)
    archived = seed["case"] in INHERITED
    matched = all(trials_match(search, _first_trials(r)) if archived else search == _first_trials(r)
                  for r in rows.values())
    forecast, = original["forecasts"]
    a, b = forecast["branches"]
    switches, changed = [], False
    for tick in range(1, LONG_TICKS+1):
        stop = tick*(seed["substeps"]//TICKS)
        x, y = (action_v314(0, seed["substeps"], branch["defects"][:stop], tick)
                for branch in (a, b))
        new = x > y + ACTION_TIE*(tick/HORIZON_TICKS)
        if new != changed:
            switches.append(tick)
        changed = new
    expected = b if changed else a
    matched &= (forecast["selected"] == expected["slot"]
                and rows["joint"]["births"][0]["winner"]["slot"] == a["slot"])
    return dict(consistent=matched, leader=a["slot"], runner_up=b["slot"],
                leader_minus_runner_action=a["action"]-b["action"], switches=switches,
                forecast_choice=forecast["selected"], lock_in_shortlist=LOCK in (a["slot"], b["slot"]))


def common_state_v317(a, b):
    if a["case"] in HOLDOUTS or a["timing"] == b["timing"]:
        return _exact_state(a, b)
    return equivalent_state(a, b)


def compare_v317(case, result, lookup, gates):
    """After identical first admissions the residual clock and later policy coincide."""
    comparison = result["comparison"] = {}
    if not result["decisions"]:
        return
    induction = work = exposure = True
    for frame, n in product(FRAMES, LEVELS):
        key = f"{frame}-{n}"
        rows = {name: lookup[case, frame, name, n] for name in ARMS}
        d = result["decisions"][key]
        seed, first = rows[SEED], rows[FIRST]
        x, y = d[SEED], d[FIRST]
        same = x["slots"][0] == y["slots"][0]
        same_slots = x["slots"] == y["slots"]
        same_times = x["birth_times"] == y["birth_times"]
        if same:
            induction &= same_slots and same_times and common_state_v317(seed, first)
            if case in HOLDOUTS:
                induction &= all(seed[k] == first[k] for k in ("attempts", "activation", "births", "vetoes"))
        expected = SHORTLIST*LONG_TICKS*(n//TICKS)
        work &= (y["forecast_count"] == 1 and y["preview_steps"] == expected
                 and all(d[arm]["preview_steps"] == d[arm]["forecast_count"] == 0
                         for arm in ARMS if arm != FIRST)
                 and all(e["live_steps"] == (len(TIMES)-1)*(n//TICKS) for e in d.values()))
        # Reconstruct packet exposure independently from active-mask lengths.
        for name, row in rows.items():
            sizes = [len(mask) for mask in row["masks"][:-1]]
            sizes.extend([COUNT]*(len(TIMES)-1-len(sizes)))
            area = math.fsum(k*(b-a) for k, a, b in zip(sizes, TIMES[:-1], TIMES[1:], strict=True))
            exposure &= abs(d[name]["packet_time"]-area) < 1e-14
        gap = field_gap(seed["arms"]["parent"]["state"], first["arms"]["parent"]["state"], frame)
        comparison[key] = dict(same_first=same, same_slots=same_slots, same_times=same_times,
                               seed_trace=seed["trace_fingerprint"], first_trace=first["trace_fingerprint"],
                               endpoint_gap=gap, same_endpoint=seed["arms"] == first["arms"],
                               packet_time_change=x["packet_time"]-y["packet_time"])
    gates[f"{case}/common_future"] = induction
    gates[f"{case}/step_budget"] = work
    gates[f"{case}/packet_exposure"] = exposure
