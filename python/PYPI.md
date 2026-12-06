# cl1norm

Fast constrained L1 solver for Python: solves `A @ x = b` in the L1 sense
(least absolute deviations) instead of least squares, which makes it robust
against outliers in `b`, optionally subject to linear equality and
inequality constraints:

    minimize   sum(|b - A @ x|)
    subject to C @ x = d,  E @ x <= f

![Outliers pull the least squares line away, the L1 fit stays](https://raw.githubusercontent.com/jnz/cl1norm/main/doc/l1_vs_l2.gif)

`cl1norm.solve_linf` solves the same problem in the Chebyshev (L∞,
minimax) sense: it minimizes `max(|b - A @ x|)` instead of the sum.

The solver is the Barrodale-Roberts simplex method (ACM Algorithm 552),
written in C, with a thin numpy layer on top. For small and medium problems
(up to a few thousand observations) it is much faster than a general LP
solver. Benchmarks, the C/C++/MATLAB interfaces and the embedded use are
described on [GitHub](https://github.com/jnz/cl1norm).

## Install

```sh
pip install cl1norm
```

Pre-compiled wheels for CPython 3.11 and later on Linux x86_64 and aarch64,
Raspberry Pi OS 64-bit and 32-bit, Windows (64- and 32-bit) and macOS (Intel
and Apple silicon). numpy is the only dependency. Elsewhere (e.g. a Pi
Zero/1) pip builds from source, which needs a C compiler.

On a Raspberry Pi (Raspberry Pi OS 64-bit, or 32-bit on a Pi 2 and newer)
pip installs into a virtual environment. PyPI has no numpy for 32-bit ARM,
so take numpy from apt there (works on 64-bit too):

```sh
sudo apt install python3-numpy
python3 -m venv --system-site-packages ~/venv
~/venv/bin/pip install cl1norm
```

## Quick start

![pip install cl1norm and a first fit](https://raw.githubusercontent.com/jnz/cl1norm/main/doc/python_quickstart.gif)

```python
import numpy as np
import cl1norm

# fit y = x[0] + x[1]*t, the 5th measurement is an outlier
t = np.arange(8.0)
y = np.array([1.0, 1.5, 2.0, 2.5, 9.0, 3.5, 4.0, 4.5])
A = np.column_stack([np.ones_like(t), t])

x = cl1norm.solve(A, y)                      # array([1. , 0.5]): outlier ignored
x_ls = np.linalg.lstsq(A, y, rcond=None)[0]  # array([1.5, 0.571]): pulled away

# offset fixed to 1.2 (C @ x = d), slope at most 0.4 (E @ x <= f)
r = cl1norm.solve(A, y, C=[1, 0], d=1.2, E=[0, 1], f=0.4, full_output=True)
r.x, r.residuals, r.error, r.iterations, r.status

# Chebyshev fit: minimize the largest residual instead of the sum
x_inf = cl1norm.solve_linf(A, y)             # array([4. , 0.5]): outlier dominates
```

## API

`cl1norm.solve(A, b, C=None, d=None, E=None, f=None, *, tol=None, maxiter=None, full_output=False)`

| argument      | size     | meaning                                        |
|---------------|----------|------------------------------------------------|
| `A`, `b`      | k × n, k | observations: minimize `sum(abs(b - A @ x))`   |
| `C`, `d`      | l × n, l | optional equality constraints `C @ x = d`      |
| `E`, `f`      | m × n, m | optional inequality constraints `E @ x <= f`   |
| `tol`         |          | simplex tolerance, `None`: default             |
| `maxiter`     |          | iteration limit, `None`: `10 * (k + l + m)`    |
| `full_output` |          | return a `Result` instead of only `x`          |

* Returns `x` (n values) or, with `full_output=True`, a `Result` with `x`,
  `residuals` (`[b - A@x, d - C@x, f - E@x]`), `error` (the minimum sum),
  `iterations`, `status`, `success` and `message`.
* Raises `cl1norm.SolverError` if no optimal solution is found (infeasible
  constraints, rounding errors, iteration limit); `err.result` holds the
  attempt. Every optimal result is checked against the input data, so a
  solution broken by rounding errors (mostly a float32 problem) raises as
  well instead of coming back as optimal. Inconsistent shapes or NaN/Inf
  raise `ValueError`, except `inf` in `f` (no upper bound).
* float32 inputs (all of them) are solved in single precision, everything
  else in double precision.
* The GIL is released while solving.

`cl1norm.solve_linf(A, b, C=None, d=None, E=None, f=None, *, tol=None, maxiter=None, full_output=False)`

* The same arguments, return values and errors as `solve`, but minimizes
  `max(abs(b - A @ x))`. In the `Result`, `error` is this minimum.
* Solved as an L1 problem in `[x, t]` with `2k` extra inequalities, so the
  default `maxiter` is `10 * (1 + l + 2k + m)`.

## Speed

Run times in milliseconds of the whole call, from numpy arrays to the
solution (the LP formulation for the other packages included), single
threaded on an Intel i5-13600KF. Robust regression problems: *k*
observations, *n* unknowns, every 7th observation an outlier; `constr` adds
*l* equality and *m* inequality constraints.

| problem (k × n)        | cl1norm | linprog | sklearn | statsmodels | CVXPY |
|------------------------|--------:|--------:|--------:|------------:|------:|
| fit 20×2               |   0.006 |     1.2 |     1.5 |        0.61 |   1.8 |
| fit 200×10             |    0.15 |     4.6 |     5.5 |         3.3 |   4.4 |
| constr 100×10 l3 m20   |   0.080 |     3.0 |       – |           – |   3.5 |
| fit 1000×20            |     3.0 |      60 |      67 |          12 |    32 |
| constr 2000×10 l3 m20  |     4.5 |     124 |       – |           – |    32 |
| fit 10000×5            |      56 |    2163 |       – |          14 |   112 |

Chebyshev (L∞) fit, `cl1norm.solve_linf`, same problems:

| problem (k × n)        | cl1norm | linprog | CVXPY |
|------------------------|--------:|--------:|------:|
| fit 20×2               |   0.016 |    0.77 |   1.8 |
| fit 200×10             |    0.12 |     2.2 |   3.9 |
| constr 100×10 l3 m20   |   0.074 |     2.0 |   3.4 |
| fit 1000×20            |     2.0 |      16 |    23 |
| constr 2000×10 l3 m20  |     2.3 |      24 |    27 |
| fit 10000×5            |      22 |      56 |    80 |

* linprog: `scipy.optimize.linprog` (HiGHS) with the usual LP formulation;
  sklearn: `QuantileRegressor(quantile=0.5, alpha=0)`, which calls linprog;
  statsmodels: `QuantReg(q=0.5)`, an approximate IRLS method; CVXPY:
  `norm1` / `norm(·, "inf")` with its default solver (Clarabel). sklearn
  and statsmodels have no constraints, sklearn is left out where its dense
  LP matrix gets too large.
* scipy 1.18, scikit-learn 1.9, statsmodels 0.15, CVXPY 1.9, HiGHS 1.16;
  cl1norm: the C extension of the PyPI wheel.
* cl1norm is 20 to 100 times faster up to a few hundred observations and
  still ahead at a few thousand; for 10000 observations the IRLS of
  statsmodels wins (with an approximate result).

## References

I. Barrodale and F. D. K. Roberts. 1980. Algorithm 552: Solution of the
Constrained L1 Linear Approximation Problem [F4]. ACM Trans. Math. Softw. 6,
2 (June 1980), 231-235. https://doi.org/10.1145/355887.355896

## License

MIT
