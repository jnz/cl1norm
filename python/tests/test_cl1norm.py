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
    for bad in (np.nan, -np.inf):
        with pytest.raises(ValueError, match="f contains NaN or -Inf"):
            cl1norm.solve(A, B, E=[[0, 1], [1, 0]], f=[0.4, bad])


@pytest.mark.parametrize("dtype", [np.float64, np.float32])
def test_inf_upper_bound_is_no_constraint(dtype):
    """f = inf: that row is left out, also next to equality constraints."""
    A_, B_ = A.astype(dtype), B.astype(dtype)
    C, d = np.array([[1.0, 1.0]], dtype), np.array([1.6], dtype)
    E = np.array([[0.0, 1.0], [1.0, 0.0]], dtype)
    f = np.array([0.4, np.inf], dtype)
    r = cl1norm.solve(A_, B_, C, d, E, f, full_output=True)
    r1 = cl1norm.solve(A_, B_, C, d, E[:1], f[:1], full_output=True)
    np.testing.assert_array_equal(r.x, r1.x)
    assert r.error == r1.error
    assert r.residuals[-1] == np.inf
    np.testing.assert_array_equal(r.residuals[:-1], r1.residuals)
    # the same for the Chebyshev fit
    x = cl1norm.solve_linf(A_, B_, C, d, E, f)
    np.testing.assert_array_equal(x, cl1norm.solve_linf(A_, B_, C, d, E[:1], f[:1]))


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


# Chebyshev fit of the readme: a cubic polynomial for exp(z) on [0, 1]
Z = np.linspace(0.0, 1.0, 51)
A_EXP = np.vander(Z, 4, increasing=True)
B_EXP = np.exp(Z)
X_EXP = [0.999456, 1.016609, 0.421677, 0.279996]


def test_linf_fit():
    r = cl1norm.solve_linf(A_EXP, B_EXP, full_output=True)
    assert r.success and r.x.shape == (4,) and r.x.dtype == np.float64
    np.testing.assert_allclose(r.x, X_EXP, atol=1e-6)
    assert r.error == pytest.approx(5.4415e-4, abs=1e-8)
    np.testing.assert_array_equal(r.residuals, B_EXP - A_EXP @ r.x)
    assert r.error == pytest.approx(np.abs(r.residuals).max(), rel=1e-12)
    # minimax: the largest error is attained at n + 1 = 5 points at least
    assert (np.abs(r.residuals) > r.error * (1 - 1e-9)).sum() >= 5
    x = cl1norm.solve_linf(A_EXP, B_EXP)
    np.testing.assert_array_equal(x, r.x)


def test_linf_constraints():
    # exact at z = 0: p(0) = x[0] = 1 (the value printed by examples/linf.py)
    r = cl1norm.solve_linf(A_EXP, B_EXP, C=[1, 0, 0, 0], d=1.0,
                           full_output=True)
    assert r.x[0] == pytest.approx(1.0, abs=1e-12)
    assert r.residuals.shape == (52,)
    assert r.residuals[51] == pytest.approx(0.0, abs=1e-12)  # d - C @ x
    # with an active inequality: z^3 coefficient at most 0.2
    E = [[0, 0, 0, 1]]
    r2 = cl1norm.solve_linf(A_EXP, B_EXP, C=[1, 0, 0, 0], d=1.0, E=E, f=0.2,
                            full_output=True)
    assert r2.x[3] == pytest.approx(0.2, abs=1e-12)
    assert r2.residuals.shape == (53,)
    assert r2.residuals[52] == pytest.approx(0.0, abs=1e-12)  # f - E @ x
    assert r2.error > r.error > 5.4415e-4
    np.testing.assert_allclose(r2.residuals[:51], B_EXP - A_EXP @ r2.x,
                               atol=0)


def test_linf_float32():
    r = cl1norm.solve_linf(A_EXP.astype(np.float32), B_EXP.astype(np.float32),
                           full_output=True)
    assert r.x.dtype == np.float32 and r.residuals.dtype == np.float32
    np.testing.assert_allclose(r.x, X_EXP, atol=1e-3)
    assert r.error == pytest.approx(5.4415e-4, rel=0.05)


def test_linf_errors_like_solve():
    with pytest.raises(ValueError, match="b must have 51 values"):
        cl1norm.solve_linf(A_EXP, B_EXP[:5])
    with pytest.raises(ValueError, match="C and d must be given together"):
        cl1norm.solve_linf(A_EXP, B_EXP, C=[1, 0, 0, 0])
    with pytest.raises(cl1norm.SolverError) as err:
        cl1norm.solve_linf(A_EXP, B_EXP, C=[[1, 0, 0, 0]] * 2, d=[1.0, 2.0])
    assert err.value.result.status == 1
    assert err.value.result.x.shape == (4,)
    assert err.value.result.residuals.shape == (53,)


def test_linf_inputs_are_not_modified():
    A0, b0 = A_EXP.copy(), B_EXP.copy()
    cl1norm.solve_linf(A_EXP, B_EXP)
    np.testing.assert_array_equal(A_EXP, A0)
    np.testing.assert_array_equal(B_EXP, b0)


def test_linf_against_linear_program():
    """The minimax error on random problems equals the one of an LP solver."""
    scipy_optimize = pytest.importorskip("scipy.optimize")
    rng = np.random.default_rng(2)
    for k, n, l, m in [(30, 3, 0, 0), (50, 5, 2, 4), (100, 10, 3, 10)]:
        A_ = rng.standard_normal((k, n))
        b_ = A_ @ rng.standard_normal(n) + rng.standard_normal(k)
        C_ = rng.standard_normal((l, n))
        d_ = rng.standard_normal(l)
        E_ = rng.standard_normal((m, n))
        f_ = np.abs(rng.standard_normal(m))  # x = 0 is feasible
        r = cl1norm.solve_linf(A_, b_, C_, d_, E_, f_, full_output=True)
        assert np.abs(C_ @ r.x - d_).max(initial=0) < 1e-9
        assert (E_ @ r.x - f_).max(initial=-1) < 1e-9
        assert r.error == pytest.approx(np.abs(b_ - A_ @ r.x).max(),
                                        rel=1e-9)

        # min t  s.t.  A x - t <= b, -A x - t <= -b, C x = d, E x <= f
        c = np.r_[np.zeros(n), 1.0]
        ones = np.ones((k, 1))
        A_ub = np.vstack([np.hstack([A_, -ones]), np.hstack([-A_, -ones]),
                          np.hstack([E_, np.zeros((m, 1))])])
        lp = scipy_optimize.linprog(
            c, A_ub=A_ub, b_ub=np.r_[b_, -b_, f_],
            A_eq=np.hstack([C_, np.zeros((l, 1))]) if l else None,
            b_eq=d_ if l else None,
            bounds=[(None, None)] * (n + 1))
        assert lp.success
        assert r.error == pytest.approx(lp.fun, rel=1e-9, abs=1e-9)


def test_docstring_example():
    failures, _ = doctest.testmod(cl1norm)
    assert failures == 0


def test_version():
    assert isinstance(cl1norm.__version__, str)
