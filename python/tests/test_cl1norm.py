"""Tests of the cl1norm Python package (pytest python/tests)."""

import doctest

import numpy as np
import pytest

import cl1norm

# the line fit of the readme: y = 1 + 0.5 t, the 5th measurement an outlier
T = np.arange(8.0)
A = np.column_stack([np.ones(8), T])
B = np.array([1.0, 1.5, 2.0, 2.5, 9.0, 3.5, 4.0, 4.5])


def test_line_fit_ignores_outlier():
    x = cl1norm.solve(A, B)
    assert x.shape == (2,)
    assert x.dtype == np.float64
    np.testing.assert_allclose(x, [1.0, 0.5], atol=1e-12)


def test_full_output():
    r = cl1norm.solve(A, B, full_output=True)
    assert r.success and r.status == 0
    assert r.message == "optimal solution found"
    np.testing.assert_allclose(r.x, [1.0, 0.5], atol=1e-12)
    np.testing.assert_allclose(r.residuals, B - A @ r.x, atol=1e-12)
    assert r.error == pytest.approx(6.0)
    assert r.iterations > 0
    x, residuals, error, iterations, status = r  # unpacks like a tuple
    assert status == 0


def test_constraints():
    C = np.array([[1.0, 0.0]])  # offset fixed to 1.2
    d = np.array([1.2])
    E = np.array([[0.0, 1.0]])  # slope at most 0.4
    f = np.array([0.4])
    r = cl1norm.solve(A, B, C, d, E, f, full_output=True)
    np.testing.assert_allclose(r.x, [1.2, 0.4], atol=1e-12)
    assert r.residuals.shape == (8 + 1 + 1,)
    np.testing.assert_allclose(r.residuals[:8], B - A @ r.x, atol=1e-12)
    assert r.error == pytest.approx(7.8)


def test_convenient_shapes():
    # 1-D C and E for a single constraint, scalar d and f, column vector b
    x = cl1norm.solve(A, B.reshape(-1, 1), C=[1, 0], d=1.2, E=[0, 1], f=0.4)
    np.testing.assert_allclose(x, [1.2, 0.4], atol=1e-12)


def test_only_inequality_constraints():
    x = cl1norm.solve(A, B, E=[[0.0, 1.0]], f=[0.4])
    assert x[1] <= 0.4 + 1e-12


def test_empty_constraints_are_ignored():
    x = cl1norm.solve(A, B, np.zeros((0, 2)), np.zeros(0))
    np.testing.assert_allclose(x, [1.0, 0.5], atol=1e-12)


def test_float32():
    x = cl1norm.solve(A.astype(np.float32), B.astype(np.float32))
    assert x.dtype == np.float32
    np.testing.assert_allclose(x, [1.0, 0.5], atol=1e-5)


def test_mixed_precision_uses_double():
    x = cl1norm.solve(A.astype(np.float32), B)
    assert x.dtype == np.float64


def test_integer_and_list_input():
    # y = 1 + t, the outlier in the middle (at the edge it would pull the fit)
    x = cl1norm.solve([[1, 0], [1, 1], [1, 2], [1, 3], [1, 4], [1, 5]],
                      [1, 2, 30, 4, 5, 6])
    assert x.dtype == np.float64
    np.testing.assert_allclose(x, [1.0, 1.0], atol=1e-12)


def test_memory_layout_does_not_matter():
    expected = cl1norm.solve(A, B)
    np.testing.assert_allclose(cl1norm.solve(np.asfortranarray(A), B), expected)
    wide = np.column_stack([A, np.zeros(8)])
    np.testing.assert_allclose(cl1norm.solve(wide[:, :2], B[::1]), expected)
    np.testing.assert_allclose(cl1norm.solve(A[::-1], B[::-1]), expected)


def test_inputs_are_not_modified():
    A0, B0 = A.copy(), B.copy()
    cl1norm.solve(A, B)
    np.testing.assert_array_equal(A, A0)
    np.testing.assert_array_equal(B, B0)


def test_infeasible_constraints_raise():
    with pytest.raises(cl1norm.SolverError) as err:
        cl1norm.solve(A, B, C=[[1, 0], [1, 0]], d=[1.0, 2.0])
    assert err.value.result.status == 1
    assert not err.value.result.success


def test_iteration_limit_raises():
    with pytest.raises(cl1norm.SolverError) as err:
        cl1norm.solve(A, B, maxiter=1)
    assert err.value.result.status == 3


@pytest.mark.parametrize("kwargs, match", [
    (dict(b=B[:5]), "b must have 8 values"),
    (dict(C=[[1, 0, 0]], d=[1]), "C must have 2 columns"),
    (dict(C=[[1, 0]], d=[1, 2]), "d must have 1 values"),
    (dict(C=[[1, 0]]), "C and d must be given together"),
    (dict(f=[1]), "E and f must be given together"),
])
def test_shape_errors(kwargs, match):
    args = dict(A=A, b=B)
    args.update(kwargs)
    with pytest.raises(ValueError, match=match):
        cl1norm.solve(**args)


def test_non_finite_input():
    b = B.copy()
    b[2] = np.nan
    with pytest.raises(ValueError, match="NaN or Inf"):
        cl1norm.solve(A, b)


def test_complex_input():
    with pytest.raises(TypeError):
        cl1norm.solve(A.astype(complex), B)


def test_against_linear_program():
    """The optimum on random problems equals the one of a general LP solver."""
    scipy_optimize = pytest.importorskip("scipy.optimize")
    rng = np.random.default_rng(1)
    for k, n, l, m in [(30, 3, 0, 0), (50, 5, 2, 4), (100, 10, 3, 10)]:
        A_ = rng.standard_normal((k, n))
        b_ = A_ @ rng.standard_normal(n) + 0.1 * rng.standard_normal(k)
        b_[::7] += 10.0  # outliers
        C_ = rng.standard_normal((l, n))
        d_ = rng.standard_normal(l)
        E_ = rng.standard_normal((m, n))
        f_ = np.abs(rng.standard_normal(m))  # x = 0 is feasible
        r = cl1norm.solve(A_, b_, C_, d_, E_, f_, full_output=True)
        assert np.abs(C_ @ r.x - d_).max(initial=0) < 1e-9
        assert (E_ @ r.x - f_).max(initial=-1) < 1e-9

        # min sum(u + v)  s.t.  A x + u - v = b, C x = d, E x <= f, u, v >= 0
        c = np.concatenate([np.zeros(n), np.ones(2 * k)])
        A_eq = np.vstack([np.hstack([A_, np.eye(k), -np.eye(k)]),
                          np.hstack([C_, np.zeros((l, 2 * k))])])
        A_ub = np.hstack([E_, np.zeros((m, 2 * k))]) if m else None
        lp = scipy_optimize.linprog(
            c, A_ub=A_ub, b_ub=f_ if m else None,
            A_eq=A_eq, b_eq=np.concatenate([b_, d_]),
            bounds=[(None, None)] * n + [(0, None)] * (2 * k))
        assert lp.success
        assert r.error == pytest.approx(lp.fun, rel=1e-9, abs=1e-9)


def test_docstring_example():
    failures, _ = doctest.testmod(cl1norm)
    assert failures == 0


def test_version():
    assert isinstance(cl1norm.__version__, str)
