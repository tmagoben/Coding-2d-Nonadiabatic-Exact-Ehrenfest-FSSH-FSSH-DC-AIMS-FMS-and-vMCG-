"""Preview checks also apply to the steps of a discarded candidate."""
from copy import deepcopy

import pytest

from gaussian_dynamics.molecular_active_v306 import molecular_active_midpoint_step_v306
from gaussian_dynamics.molecular_midpoint_v302 import _state_payload
from gaussian_dynamics.pre_ml_contract_v294 import stable_hash_v294
from gaussian_dynamics.v309_moving import _append, _dictionary, _model
from gaussian_dynamics.v313_joint import INITIAL, SOLVERS
from gaussian_dynamics.v314_steps import compact_steps_v314, valid_diagnostics_v314


@pytest.fixture(scope="module")
def sample():
    state, bridge = _model("reverse", "moving", cases=INITIAL)
    state = _append(state, next(_dictionary(state, set()))[1])
    cfg, mask, times = SOLVERS["reverse"], [True, False], [.0005, .001]
    start, steps = _state_payload(state), []
    for t in times:
        step = molecular_active_midpoint_step_v306(
            state, bridge, bridge.grid, t-state.time_au, active_shape_mask=mask,
            settings=cfg, require_full_rank=True)
        steps.append(step.receipt)
        state = step.after
    return steps, start, mask, times, cfg, bridge.grid.fingerprint


def test_preview_mesh_and_defects(sample):
    steps, *args = sample
    result = compact_steps_v314(*sample)
    assert result["defects"] == [s["midpoint_tdse_defect_norm"] for s in steps]
    d = result["diagnostics"]
    assert valid_diagnostics_v314(d, 2) and not valid_diagnostics_v314(d, 3)
    assert valid_diagnostics_v314(dict(d, midpoint_metric_condition=1e10, midpoint_svd_residual=2e-8), 2)
    for k, v in [("energy_hartree_drift", 1e-6), ("norm_drift", 2e-6), ("microsteps", 2.),
                 ("midpoint_svd_residual", float("nan")), ("midpoint_null_rhs_relative", True)]:
        assert not valid_diagnostics_v314(dict(d, **{k: v}), 2)
    with pytest.raises(ValueError):
        compact_steps_v314(steps[:1], *args)
    with pytest.raises(ValueError):
        compact_steps_v314([dict(steps[0], fingerprint="bad"), steps[1]], *args)


@pytest.mark.parametrize("change", [
    lambda s: s.update(midpoint_metric_rank=19),
    lambda s: s.update(require_full_rank=False),
    lambda s: s["active_parameter_indices"].__setitem__(-1, 23),
    lambda s: s["before"]["p"][0].__setitem__(0, .3),
    lambda s: s["after"]["p"][1].__setitem__(0, 0.),
    lambda s: s.update(dt=.0004),
    lambda s: s["settings"].update(absolute_tolerance=2e-10),
    lambda s: s.update(hamiltonian_fingerprint="other"),
    lambda s: s.update(midpoint_tdse_defect_norm=-1.),
    lambda s: s.update(scaled_midpoint_residual=1.01),
    lambda s: s["after_observables"].update(energy_hartree=1.),
    lambda s: s["center_transport_audits"][0]["audit"].update(passed=False),
])
def test_resealed_invalid_preview(sample, change):
    steps, *args = deepcopy(sample)
    last = steps[-1]
    change(last)
    del last["fingerprint"]
    last["fingerprint"] = stable_hash_v294(last)
    with pytest.raises(ValueError):
        compact_steps_v314(steps, *args)
