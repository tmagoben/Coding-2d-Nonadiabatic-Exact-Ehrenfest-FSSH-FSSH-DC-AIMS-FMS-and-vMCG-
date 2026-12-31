"""Cross-run comparisons only. Replay and within-run comparisons remain exact."""
from functools import cache
from math import isclose

from .analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from .molecular_midpoint_v302 import _state_from_payload
from .v308_basis import GRID
from .v308_reference import norm
from .v308_spatial import physical_field_v308
from .v314_horizon import HORIZON_TICKS, LONG_TICKS
from .v315_analysis import _first_trials, first_comparison_v315
from .v315_benchmark import _exact_state
from .v315_margin import SELECTIVE
from .v316_first import FIRST, INHERITED

FIELD_LIMIT = 1e-10
DEFECT_LIMIT = 1e-12
GAIN_LIMIT = 1e-14
CONDITION_RTOL = 1e-7


@cache
def _gauge(frame):
    return analytic_soc_fixture_v307()[3] if frame == "moving" else None


def field_gap(a, b, frame):
    gauge = _gauge(frame)
    x, y = (_state_from_payload(state) for state in (a, b))
    if x.time_au != y.time_au or x.ngaussian != y.ngaussian:
        raise ValueError("different state times or packet counts")
    return norm(physical_field_v308(x, GRID.x, gauge) - physical_field_v308(y, GRID.x, gauge), GRID.h)


def samples_match(a, b):
    return len(a) == len(b) and all(abs(x-y) <= DEFECT_LIMIT for x, y in zip(a, b))


def trials_match(a, b):
    """Match all discrete guards exactly, including reasons for rejected slots."""
    if len(a) != len(b):
        return False
    for x, y in zip(a, b):
        if x.keys() != y.keys():
            return False
        for k, v in x.items():
            if v == y[k]:
                continue
            if v is None or y[k] is None:
                return False
            if k in ("condition", "basis_condition"):
                if not isclose(v, y[k], rel_tol=CONDITION_RTOL):
                    return False
            elif k not in ("predicted_gain", "measured_gain") or abs(v-y[k]) > GAIN_LIMIT:
                return False
    return True


def compare_first_v316(rows):
    """Retain exact checks among controls and on entirely fresh launches."""
    if rows[FIRST]["case"] not in INHERITED:
        return first_comparison_v315(rows)
    first = first_comparison_v315({k: v for k, v in rows.items() if k != FIRST})
    first["consistent"] &= trials_match(_first_trials(rows[FIRST]), _first_trials(rows[SELECTIVE]))
    return first


def compare_state_v316(a, b):
    cross_run = (a["timing"] == FIRST) != (b["timing"] == FIRST)
    if a["case"] not in INHERITED or not cross_run:
        return _exact_state(a, b)
    return equivalent_state(a, b)


def equivalent_state(a, b):
    """Compare archived and fresh live states in their common physical frame."""
    x, y = (row["arms"]["parent"] for row in (a, b))
    return (x["ids"] == y["ids"] and x["mask"] == y["mask"] and a["masks"] == b["masks"]
            and a["diagnostics"]["microsteps"] == b["diagnostics"]["microsteps"]
            and samples_match(a["increments"], b["increments"])
            and field_gap(a["fork"], b["fork"], a["frame"]) <= FIELD_LIMIT
            and field_gap(x["state"], y["state"], a["frame"]) <= FIELD_LIMIT)


def initial_forecast_matches(a, b, frame):
    return (a["tick"] == b["tick"] == 0 and a["selected"] == b["selected"]
            and len(a["branches"]) == len(b["branches"]) == 2
            and all(x["slot"] == y["slot"] and samples_match(x["defects"], y["defects"])
                    and abs(x["action"]-y["action"])*HORIZON_TICKS/LONG_TICKS <= GAIN_LIMIT
                    and field_gap(x["endpoint"], y["endpoint"], frame) <= FIELD_LIMIT
                    for x, y in zip(a["branches"], b["branches"])))
