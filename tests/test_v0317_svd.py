"""Retry a failed LAPACK driver without bypassing the TDVP acceptance checks."""
import numpy as np
import pytest
from scipy import linalg

from gaussian_dynamics.curved_basis_adaptation_v292 import _svd_real_solve


def _nonconvergence(*args, **kwargs):
    raise np.linalg.LinAlgError("SVD did not converge")


def test_retry_same_metric_only_on_nonconvergence(monkeypatch):
    a = np.array([[3., .5], [.5, 2.]])
    b = np.array([.2, -.3])
    driver = linalg.svd
    calls = []

    def observe(matrix, **kwargs):
        np.testing.assert_array_equal(matrix, a)
        calls.append(kwargs["lapack_driver"])
        return driver(matrix, **kwargs)

    monkeypatch.setattr(linalg, "svd", observe)
    x, primary = _svd_real_solve(a, b)
    assert calls == []
    monkeypatch.setattr(np.linalg, "svd", _nonconvergence)
    y, retry = _svd_real_solve(a, b)
    assert calls == ["gesvd"]
    assert retry.rank == primary.rank == 2
    np.testing.assert_allclose(retry.singular_values, primary.singular_values, rtol=1e-14)
    np.testing.assert_allclose(x, y, atol=1e-15, rtol=0.)
    np.testing.assert_allclose(a @ y, b, atol=1e-15, rtol=0.)


def test_retry_does_not_restore_discarded_directions_or_suppress_failures(monkeypatch):
    monkeypatch.setattr(np.linalg, "svd", _nonconvergence)
    a = np.diag([1., 1e-11])
    x, receipt = _svd_real_solve(a, [1., 0.])
    assert receipt.rank == 1 and receipt.cutoff == 1e-10
    np.testing.assert_array_equal(x, [1., 0.])
    with pytest.raises(ValueError, match="null space"):
        _svd_real_solve(a, [0., 1.])
    with pytest.raises(ValueError, match="ill-conditioned"):
        _svd_real_solve(np.diag([1., 1e-6]), [1., 1.], max_cond=1e5)
    with pytest.raises(ValueError, match="residual"):
        _svd_real_solve(np.array([[1., 1.], [-1., 1.]]), [1., 0.])
    monkeypatch.setattr(linalg, "svd", _nonconvergence)
    with pytest.raises(np.linalg.LinAlgError):
        _svd_real_solve(a, [1., 0.])
    with pytest.raises(ValueError, match="non-finite"):
        _svd_real_solve(a, [np.nan, 0.])
