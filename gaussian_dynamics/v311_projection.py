"""Orthogonal endpoint error at fixed packet shapes on a uniform SOC grid."""
import numpy as np

from .curved_basis_adaptation_v292 import _gaussian_value
from .v308_basis import MAX_CONDITION
from .v308_spatial import physical_field_v308


def projection_errors_v311(state, grid, gauge, reference):
    """Split the weighted physical error into Gaussian-span and orthogonal parts.

    For this complete four-state frame, each center rotation is unitary. The
    complex coefficient space in the fixed frame is therefore the same scalar
    Gaussian span on each of four columns. No fitted state enters propagation.
    """
    x = grid.x
    reference = np.asarray(reference, dtype=complex)
    if reference.shape != (len(x), 4) or not np.all(np.isfinite(reference)):
        raise ValueError("expected a finite four-state reference on this grid")
    field = physical_field_v308(state, x, gauge)
    phi = np.column_stack([_gaussian_value(state, i, x[:, None]) for i in range(state.ngaussian)])
    root_h = np.sqrt(grid.h)
    u, s, _ = np.linalg.svd(root_h * phi, full_matrices=False)
    rank = int(np.count_nonzero(s > max(1e-12, s[0]/MAX_CONDITION)))
    if rank != state.ngaussian:
        raise ValueError("deficient or ill-conditioned endpoint basis")

    # Project the small difference directly to avoid cancellation between
    # two unit-sized wavefunctions. Verify that the numerical field lies in span.
    def project(y):
        return u @ (u.conj().T @ y)

    actual = root_h * field
    if np.linalg.norm(actual-project(actual)) > 1e-12:
        raise ValueError("physical endpoint is outside its declared Gaussian span")
    error = actual - root_h * reference
    inside = project(error)
    outside = error - inside
    total, floor, in_span = (float(np.linalg.norm(v)) for v in (error, outside, inside))
    closure = abs(total**2 - floor**2 - in_span**2)
    if (not np.isfinite(closure) or closure > 1e-12 * total**2
            or np.linalg.norm(u.conj().T @ outside) > 1e-12 * total):
        raise ValueError("orthogonal endpoint error identity failed")
    return dict(total=total, floor=floor, in_span=in_span, rank=rank,
                condition=float(s[0]/s[-1]), closure=closure)


def birth_transfer_v311(before, after, grid, gauge, reference):
    """Check the change of projection at an unseeded, nested birth.

    The new unit vector is the component of the last Gaussian normal to the
    previous spatial span. Its four reference amplitudes measure exactly how
    much *squared* error changes category, with no physical jump.
    """
    if (before.time_au != after.time_au or after.ngaussian != before.ngaussian+1
            or np.any(after.coefficients[-1]) or any(
                not np.array_equal(getattr(before, k), getattr(after, k)[:-1])
                for k in ("q", "p", "width_matrices", "chirp_matrices", "coefficients"))):
        raise ValueError("expected a nested zero-amplitude birth")
    pre = projection_errors_v311(before, grid, gauge, reference)
    post = projection_errors_v311(after, grid, gauge, reference)
    x = grid.x[:, None]
    basis = np.column_stack([_gaussian_value(after, i, x) for i in range(after.ngaussian)])
    q, _ = np.linalg.qr(np.sqrt(grid.h)*basis, mode="reduced")
    transfer = float(np.linalg.norm(q[:, -1].conj() @ (np.sqrt(grid.h)*reference)))
    balance = max(abs(pre["floor"]**2 - post["floor"]**2 - transfer**2),
                  abs(post["in_span"]**2 - pre["in_span"]**2 - transfer**2))
    if abs(pre["total"]-post["total"]) > 1e-12 or balance > 1e-17:
        raise ValueError("unbalanced nested projection")
    return dict(time=before.time_au, before=pre, after=post, transfer=transfer, balance=balance)
