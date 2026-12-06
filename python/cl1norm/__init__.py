"""cl1norm: constrained L1 (least absolute deviations) solver.

Solves ``A @ x = b`` in the L1 sense, i.e. finds the ``x`` that minimizes
``sum(abs(b - A @ x))``, optionally subject to ``C @ x = d`` and
``E @ x <= f``. Robust against outliers in ``b``. :func:`solve_linf`
minimizes ``max(abs(b - A @ x))`` (Chebyshev fit) instead.

The solver is the Barrodale-Roberts simplex method (ACM Algorithm 552) in C,
see https://github.com/jnz/cl1norm.

    >>> import numpy as np, cl1norm
    >>> t = np.arange(8.0)
    >>> A = np.column_stack([np.ones(8), t])
    >>> b = np.array([1.0, 1.5, 2.0, 2.5, 9.0, 3.5, 4.0, 4.5])  # 9.0: outlier
    >>> cl1norm.solve(A, b)
    array([1. , 0.5])
"""

from typing import NamedTuple, Optional

import numpy as np

from . import _cl1norm

__version__ = "2.2.0"

__all__ = ["solve", "solve_linf", "Result", "SolverError"]

# return codes of cl1_solve_double() / cl1_solve_float() that come from the
# solver itself; anything above is an argument error the wrapper prevents
_MESSAGES = {
    0: "optimal solution found",
    1: "no feasible solution to the constraints",
    2: "calculations terminated prematurely due to rounding errors",
    3: "maximum number of iterations reached",
}


class Result(NamedTuple):
    """Full result of :func:`solve` (``full_output=True``).

    Attributes:
        x: the solution, ``n`` values.
        residuals: ``[b - A@x, d - C@x, f - E@x]``, ``k + l + m`` values.
        error: the minimum ``sum(abs(b - A@x))``.
        iterations: number of simplex iterations.
        status: 0 optimal, 1 infeasible constraints, 2 rounding errors,
            3 iteration limit reached.
    """

    x: np.ndarray
    residuals: np.ndarray
    error: float
    iterations: int
    status: int

    @property
    def success(self) -> bool:
        """True if an optimal solution was found."""
        return self.status == 0

    @property
    def message(self) -> str:
        """The status as text."""
        return _MESSAGES.get(self.status, "unknown status %d" % self.status)


class SolverError(RuntimeError):
    """Raised by :func:`solve` if no optimal solution was found.

    The ``result`` attribute holds the :class:`Result` of the attempt.
    """

    def __init__(self, result: Result):
        super().__init__("cl1norm: %s (status %d)" % (result.message, result.status))
        self.result = result


def _matrix(name, M, dtype, n):
    M = np.asarray(M, dtype=dtype)
    if M.ndim == 1:  # a single constraint row, e.g. C=[1, 0]
        M = M.reshape(1, -1)
    if M.ndim != 2:
        raise ValueError("%s must be a 2-D array, got shape %s" % (name, M.shape))
    if n is not None and M.shape[1] != n:
        raise ValueError("%s must have %d columns (like A), got shape %s"
                         % (name, n, M.shape))
    return np.ascontiguousarray(M)


def _vector(name, v, dtype, rows, matrix_name):
    v = np.asarray(v, dtype=dtype)
    if v.ndim == 2 and v.shape[1] == 1:  # column vector
        v = v[:, 0]
    elif v.ndim == 0:  # scalar for a single constraint, e.g. d=1.2
        v = v.reshape(1)
    if v.ndim != 1 or v.shape[0] != rows:
        raise ValueError("%s must have %d values (the rows of %s), got shape %s"
                         % (name, rows, matrix_name, v.shape))
    return np.ascontiguousarray(v)


def _prepare(A, b, C, d, E, f):
    """Checks and converts the inputs of :func:`solve` / :func:`solve_linf`.

    Returns ``(A, b, C, d, E, f, dtype)`` as contiguous arrays of one dtype;
    ``C, d`` and ``E, f`` are ``None`` if not given or empty.
    """
    if (C is None) != (d is None):
        raise ValueError("C and d must be given together")
    if (E is None) != (f is None):
        raise ValueError("E and f must be given together")

    A, b, C, d, E, f = (None if v is None else np.asarray(v)
                        for v in (A, b, C, d, E, f))
    given = [v for v in (A, b, C, d, E, f) if v is not None]
    if any(np.iscomplexobj(v) for v in given):
        raise TypeError("cl1norm: complex input is not supported")
    single = np.result_type(*given) == np.float32
    dtype = np.float32 if single else np.float64

    A = _matrix("A", A, dtype, None)
    k, n = A.shape
    if k < 1 or n < 1:
        raise ValueError("A must have at least one row and one column")
    b = _vector("b", b, dtype, k, "A")

    if C is not None:
        C = _matrix("C", C, dtype, n)
        d = _vector("d", d, dtype, C.shape[0], "C")
    l = 0 if C is None else C.shape[0]
    if E is not None:
        E = _matrix("E", E, dtype, n)
        f = _vector("f", f, dtype, E.shape[0], "E")
    m = 0 if E is None else E.shape[0]
    if l == 0:
        C = d = None
    if m == 0:
        E = f = None

    for name, v in (("A", A), ("b", b), ("C", C), ("d", d), ("E", E)):
        if v is not None and not np.isfinite(v).all():
            raise ValueError("%s contains NaN or Inf" % name)
    # f = +inf is allowed: no upper bound, the row is left out
    if f is not None and (np.isnan(f).any() or (f == -np.inf).any()):
        raise ValueError("f contains NaN or -Inf (+Inf is allowed: no bound)")

    return A, b, C, d, E, f, dtype


def _run(A, b, C, d, E, f, dtype, tol, maxiter):
    """Solves the prepared L1 problem, returns a :class:`Result`."""
    k, n = A.shape
    l = 0 if C is None else C.shape[0]
    m = 0 if E is None else E.shape[0]
    x = np.empty(n, dtype=dtype)
    res = np.empty(k + l + m, dtype=dtype)
    status, error, iterations = _cl1norm.solve(
        k, l, m, n, A, b, C, d, E, f,
        0.0 if tol is None else float(tol),
        0 if maxiter is None else int(maxiter),
        x, res, dtype == np.float32)
    if status not in _MESSAGES:
        raise RuntimeError("cl1norm: internal error, return code %d" % status)
    return Result(x, res, error, iterations, status)


def solve(A, b, C=None, d=None, E=None, f=None, *,
          tol: Optional[float] = None, maxiter: Optional[int] = None,
          full_output: bool = False):
    """Solve ``A @ x = b`` in the L1 sense, optionally with constraints.

    Minimizes ``sum(abs(b - A @ x))`` subject to ``C @ x = d`` and
    ``E @ x <= f``.

    Args:
        A: ``k x n`` matrix, one row per observation.
        b: ``k`` observations.
        C, d: optional equality constraints ``C @ x = d``, ``C`` is
            ``l x n``. A single constraint can be given as a 1-D ``C`` and
            a scalar ``d``.
        E, f: optional inequality constraints ``E @ x <= f``, ``E`` is
            ``m x n``. ``f`` may hold ``inf`` (no upper bound).
        tol: tolerance of the simplex method. ``None`` (or ``<= 0``) selects
            the default, 2e-11 in double and 1e-5 in single precision.
        maxiter: iteration limit. ``None`` (or ``<= 0``) selects
            ``10 * (k + l + m)``.
        full_output: return a :class:`Result` instead of only ``x``.

    Precision: float32 inputs (all of them) are solved in single precision,
    everything else in double precision.

    Returns:
        ``x`` (``n`` values), or a :class:`Result` if ``full_output`` is set.

    Raises:
        ValueError: inconsistent shapes, or NaN/Inf in the input (except
            ``+inf`` in ``f``).
        SolverError: no optimal solution (infeasible constraints, rounding
            errors or iteration limit); ``err.result`` holds the attempt.
    """
    A, b, C, d, E, f, dtype = _prepare(A, b, C, d, E, f)
    result = _run(A, b, C, d, E, f, dtype, tol, maxiter)
    if result.status != 0:
        raise SolverError(result)
    return result if full_output else result.x


def solve_linf(A, b, C=None, d=None, E=None, f=None, *,
               tol: Optional[float] = None, maxiter: Optional[int] = None,
               full_output: bool = False):
    """Solve ``A @ x = b`` in the Chebyshev (L-infinity, minimax) sense.

    Minimizes ``max(abs(b - A @ x))`` subject to ``C @ x = d`` and
    ``E @ x <= f``. The arguments, return values and errors are those of
    :func:`solve`; only the norm differs.

    The problem is solved as an L1 problem in ``z = [x, t]``: minimize
    ``|t|`` subject to ``-t <= b - A @ x <= t`` (``2k`` inequalities) and
    the constraints of the original problem.

    Args:
        A, b, C, d, E, f, tol: as in :func:`solve`.
        maxiter: iteration limit. ``None`` (or ``<= 0``) selects
            ``10 * (1 + l + 2k + m)``, the default of the L1 problem.
        full_output: return a :class:`Result` instead of only ``x``. Its
            ``error`` is the minimum ``max(abs(b - A@x))``, its
            ``residuals`` are ``[b - A@x, d - C@x, f - E@x]``.

    Returns:
        ``x`` (``n`` values), or a :class:`Result` if ``full_output`` is set.

    Raises:
        ValueError, TypeError, SolverError: as in :func:`solve`.
    """
    A, b, C, d, E, f, dtype = _prepare(A, b, C, d, E, f)
    k, n = A.shape

    def with_t(M, t_coef):  # append the column of t
        return np.hstack([M, np.full((M.shape[0], 1), t_coef, dtype=dtype)])

    obj = np.zeros((1, n + 1), dtype=dtype)
    obj[0, n] = 1                             # the only observation: |t|
    Ez = [with_t(A, -1), with_t(-A, -1)]      # A@x - t <= b, -A@x - t <= -b
    fz = [b, -b]
    if E is not None:
        Ez.append(with_t(E, 0))
        fz.append(f)
    Cz = None if C is None else with_t(C, 0)
    r = _run(obj, np.zeros(1, dtype=dtype), Cz, d,
             np.ascontiguousarray(np.vstack(Ez)), np.concatenate(fz),
             dtype, tol, maxiter)

    x = r.x[:n].copy()
    residuals = [b - A @ x]
    if C is not None:
        residuals.append(d - C @ x)
    if E is not None:
        residuals.append(f - E @ x)
    result = Result(x, np.concatenate(residuals), float(r.x[n]),
                    r.iterations, r.status)
    if result.status != 0:
        raise SolverError(result)
    return result if full_output else x
