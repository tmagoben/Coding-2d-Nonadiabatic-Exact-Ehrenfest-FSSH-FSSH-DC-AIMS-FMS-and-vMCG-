"""Challenge the locked first choice, subsequent free choices and shape binding."""
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest

from gaussian_dynamics.analytic_soc_bridge_v307 import analytic_soc_fixture_v307
from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v309_moving import CFG
from gaussian_dynamics.v313_benchmark import _incomplete_metric
from gaussian_dynamics.v317_receipts import (_check_initial, _rejected_activation,
                                              compact_seed_v317, seed_history_v317)
from gaussian_dynamics.v317_seed import CASES, FIRST, LOCK, SEED, SHAPES, TRACE_SCHEMA


@pytest.fixture(scope="module")
def left():
    # The two archived policies have opposite first choices. Use their trial
    # histories as fixtures without rerunning either trajectory in this unit test.
    src = Path(__file__).resolve().parents[1] / "results/v0316_first_evidence.json"
    rows = json.loads(src.read_text())["rows"]
    return {r["timing"]: r for r in rows
            if (r["case"], r["frame"], r["substeps"]) == ("left", "fixed", 5)}


def _candidate(row):
    return dict(deepcopy(row), shape=list(SHAPES["left"]), timing=SEED, forecasts=[])


def test_lock_overrides_the_initial_argmax_only(left):
    valid = _candidate(left[FIRST])
    _, events = seed_history_v317(valid)
    assert events[0][1][0] != events[0][3] == LOCK
    assert all(ticks == 0 for _, _, ticks, _ in events)
    assert all(slots[0] == selected for _, slots, _, selected in events[1:])
    assert seed_history_v317(_candidate(left["joint"])) is None

    # A later admissible runner-up now wins, while the recorded slot and
    # its trial data are still internally consistent. The lock cannot persist.
    search = valid["attempts"][1]["attempt"]
    loser = next(t for t in search["trials"] if t["reason"] == "not_selected")
    gain = 2*valid["births"][1]["winner"]["predicted_gain"]
    loser.update(predicted_gain=gain, measured_gain=gain)
    assert seed_history_v317(valid) is None


@pytest.mark.parametrize("change", ["width", "chirp", "offset", "clock", "solver", "rank", "forecast", "shape"])
def test_seed_history_rejects_resealed_substitutions(left, change):
    row = _candidate(left[FIRST])
    if change == "width":
        row["shape"][0] *= 1.1
    elif change == "chirp":
        for state in (row["fork"], row["arms"]["parent"]["state"]):
            state["chirp_matrices"][1][0][0] += .1
    elif change == "offset":
        for state in (row["fork"], row["arms"]["parent"]["state"]):
            state["p"][1][0] -= .01
    elif change == "clock":
        row["increments"][0] = 0.
    elif change == "solver":
        row["midpoint_settings"]["maximum_iterations"] += 1
    elif change == "rank":
        row["activation"]["trial_metric_rank"] = 64
    elif change == "forecast":
        row["forecasts"] = left[FIRST]["forecasts"]
    else:
        del row["shape"]
    row.pop("fingerprint")
    row["fingerprint"] = stable_hash_v294(row)
    assert seed_history_v317(row) is None


def test_low_population_must_not_claim_a_trial_metric(left):
    row = _candidate(left[FIRST])
    threshold = CFG.inherited.newborn_activation_population
    row["case"] = "chirp_left"
    trial = row["activation"]
    trial.update(reason="insufficient_coefficient_population", coefficient_norm_squared=threshold/4)
    for key in trial.keys() - {"activated", "packet_id", "packet_index", "reason", "coefficient_norm_squared"}:
        trial[key] = None
    assert not _rejected_activation(row)  # recorded veto alone cannot change fork population
    row["fork"]["coefficients_real"][1] = [np.sqrt(threshold/4), 0., 0., 0.]
    row["fork"]["coefficients_imag"][1] = [0.]*4
    assert _rejected_activation(row) and not _incomplete_metric(row)
    assert not _rejected_activation(dict(row, case="left"))
    for key, value in trial.items():
        if value is None:
            trial[key] = 0
            assert not _rejected_activation(row)
            trial[key] = None
    trial["coefficient_norm_squared"] = threshold
    assert not _rejected_activation(row)


@pytest.mark.parametrize("case,frame", [("width_left", "moving"), ("chirp_right", "fixed")])
def test_raw_parent_is_the_declared_physical_singlet(case, frame):
    q, p = CASES[case]
    width, chirp = SHAPES[case]
    state = analytic_soc_fixture_v307(q0=q, p0=p, moving=frame == "moving")[0]
    coeff = np.vstack([state.coefficients, np.zeros((1, 4))])
    initial = dict(q=[[q], [q]], p=[[p], [p+np.sqrt(width)]], time_au=0.,
                   width_matrices=[[[width]], [[width]]], chirp_matrices=[[[chirp]], [[chirp]]],
                   coefficients_real=coeff.real.tolist(), coefficients_imag=coeff.imag.tolist())
    trace = dict(case=case, frame=frame, substeps=5, timing=SEED, schema=TRACE_SCHEMA,
                 initial=[q, p], shape=[width, chirp], prefix=[dict(after=initial)])
    _check_initial(trace)
    for field in ("width_matrices", "chirp_matrices", "coefficients_real", "coefficients_imag"):
        changed = deepcopy(trace)
        values = changed["prefix"][0]["after"][field]
        if field.endswith("matrices"):
            values[0][0][0] += .1
        else:
            values[0][0] += .1
        changed["fingerprint"] = stable_hash_v294(changed)
        with pytest.raises(ValueError, match="Gaussian|singlet"):
            compact_seed_v317(changed)
