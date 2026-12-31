"""Rescore archived SOC endpoints without importing archived measurements."""
from itertools import product

from .pre_ml_contract_v294 import stable_hash_v294
from .v308_reference import CASES
from .v308_spatial import FRAMES
from .v309_benchmark import LEVELS, audit_moving_v309
from .v310_benchmark import _audit_pairs
from .v311_births import JOBS, PLANS

V309_ROWS_HASH = "16b311b7651ed19c0d0218ac11681f731e7baba2dd9246b3426077cb5fe6b4b4"
V311_ROWS_HASH = "8e3be71d8849782f037c932d6d692d4a6290a5dc6494adbcebda83f8f59f958c"


def check_controls_v312(v309_rows, v311_rows):
    if stable_hash_v294(v309_rows) != V309_ROWS_HASH:
        raise ValueError("v0.30.9 control rows changed")
    if stable_hash_v294(v311_rows) != V311_ROWS_HASH:
        raise ValueError("v0.30.11 control rows changed")


def control_scores_v312(v309_rows, v311_rows):
    """Rebuild fixed-frame FD and sine errors for each case, gauge and mesh.

    The historical eight-packet arm is the unpruned early continuation with
    just the parent moving. It has no corresponding two-moving-shape arm.
    """
    check_controls_v312(v309_rows, v311_rows)

    # Both audits verify ordered coverage, row seals, actual packet counts,
    # activation histories, solver diagnostics and physical gauge agreement.
    old, old_gates = audit_moving_v309(v309_rows)
    matched, gates = _audit_pairs(v311_rows, JOBS, PLANS)
    # The published v0.30.11 accuracy misses remain valid comparison data.
    if not all(old_gates.values()) or not all(v for k, v in gates.items() if not k.endswith(":references")):
        raise ValueError("archived SOC control validation failed")
    scores = {}
    for case, frame, n in product(CASES, FRAMES, LEVELS):
        mesh = f"{frame}-{n}"
        keep = old[case]["early"]["endpoints"][mesh]["keep"]
        scores[case, frame, n] = {"eight": {"parent": keep}, **matched[case]["endpoints"][mesh]}
    return scores
