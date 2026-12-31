"""Independent candidate ordering, eligibility, tie and veto checks."""
import math

import pytest

from gaussian_dynamics.v309_moving import BIRTH_LIMIT, CFG
from gaussian_dynamics.v313_candidates import validate_trials_v313


def _attempt(used=()):
    slots = [f"{kind}:{n:+d}" for scale in (1, 2, 3) for kind in ("momentum", "position")
             for n in (-scale, scale)]
    dimension = 8*(2+len(used)) + 4
    trials = [dict(slot=s, reason="not_selected", rank=dimension, dimension=dimension,
                   condition=2e4, basis_condition=200., block_rank=8, predicted_gain=1e-6,
                   measured_gain=1e-6, state_loss=0., energy_jump_hartree=0.)
              for s in slots if s not in used]
    trials[1].update(reason="admitted", predicted_gain=2e-6, measured_gain=2e-6)
    return dict(selected=trials[1]["slot"], trials=trials)


def test_recompute_argmax_and_first_eligible_tie():
    attempt = _attempt()
    assert validate_trials_v313(attempt, set())
    early, best, *_ = attempt["trials"]
    tied = best["predicted_gain"] - 1e-14
    early.update(predicted_gain=tied, measured_gain=tied)
    assert not validate_trials_v313(attempt, set())
    assert validate_trials_v313(attempt, set(), required_slot=best["slot"])
    early["reason"], best["reason"] = "admitted", "not_selected"
    attempt["selected"] = early["slot"]
    assert validate_trials_v313(attempt, set())
    below = math.nextafter(tied, 0.)
    early.update(predicted_gain=below, measured_gain=below)
    assert not validate_trials_v313(attempt, set())
    assert validate_trials_v313(attempt, set(), required_slot=early["slot"])


def test_veto_requires_absence_of_eligible_choices():
    attempt = _attempt()
    rows = attempt["trials"]
    attempt["selected"] = None
    blocked = rows[1]["slot"]
    rows[1] = dict(slot=blocked, reason="metric_rejected")
    assert not validate_trials_v313(attempt, set())
    assert validate_trials_v313(attempt, set(), required_slot=blocked)
    for i, row in enumerate(rows):
        rows[i] = dict(slot=row["slot"], reason="metric_rejected", dimension=20,
                       rank=19, condition=30.)
    assert validate_trials_v313(attempt, set())
    rows[0]["rank"] = 20
    assert not validate_trials_v313(attempt, set())
    rows[0]["condition"] = BIRTH_LIMIT + 1
    assert validate_trials_v313(attempt, set())


@pytest.mark.parametrize("field,value", [
    ("condition", BIRTH_LIMIT+1), ("basis_condition", 1e6), ("rank", 19),
    ("dimension", 28), ("block_rank", 7), ("reason", "admitted"),
    ("predicted_gain", 2.1e-6), ("measured_gain", 0.), ("state_loss", 2e-24),
    ("energy_jump_hartree", -2e-12), ("slot", "momentum:+1"), ("reason", "basis_rejected"),
    ("reason", "residual_rejected"), ("measured_gain", math.nan), ("condition", math.inf),
])
def test_mutating_even_an_unselected_row_invalidates_search(field, value):
    attempt = _attempt()
    attempt["trials"][0][field] = value
    assert not validate_trials_v313(attempt, set())


def test_reject_low_gain_and_incomplete_or_reordered_dictionary():
    used = {"momentum:+1"}
    attempt = _attempt(used)
    assert validate_trials_v313(attempt, used)
    assert not validate_trials_v313(attempt, set())
    assert not validate_trials_v313(attempt, used, "momentum:+1")
    rows = attempt["trials"]
    assert not validate_trials_v313(dict(attempt, trials=rows[:-1]), used)
    assert not validate_trials_v313(dict(attempt, trials=rows[::-1]), used)
    gain = CFG.minimum_predicted_residual_reduction / 2
    rows[-1].update(predicted_gain=gain, measured_gain=gain)
    assert not validate_trials_v313(attempt, used)
    rows[-1]["reason"] = "residual_rejected"
    del rows[-1]["state_loss"], rows[-1]["energy_jump_hartree"]
    assert validate_trials_v313(attempt, used)


def test_winner_identity_and_dictionary_exhaustion():
    attempt = _attempt()
    assert not validate_trials_v313(dict(attempt, selected=None), set())
    assert not validate_trials_v313(dict(attempt, selected="position:+2"), set())
    assert not validate_trials_v313(attempt, {"position:-4"})
    used = {row["slot"] for row in attempt["trials"][:6]}
    assert not validate_trials_v313(_attempt(used), used)


def test_cannot_hide_an_outranking_full_block_behind_a_residual_veto():
    attempt = _attempt()
    loser = attempt["trials"][0]
    loser.update(reason="residual_rejected", predicted_gain=3e-6, measured_gain=3e-6)
    del loser["state_loss"], loser["energy_jump_hartree"]
    assert not validate_trials_v313(attempt, set())
    loser["block_rank"] = 6
    assert validate_trials_v313(attempt, set())
