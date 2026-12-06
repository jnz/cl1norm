CL1NORM: Simplex L1 Solver Function
===================================

[![tests](https://github.com/jnz/cl1norm/actions/workflows/tests.yml/badge.svg)](https://github.com/jnz/cl1norm/actions/workflows/tests.yml)
[![PyPI](https://img.shields.io/pypi/v/cl1norm)](https://pypi.org/project/cl1norm/)
[![C99](https://img.shields.io/badge/language-C99-blue)](src/cl1norm.h)

cl1norm solves A\*x = b in the L1 sense instead of least squares, optionally
with linear equality and inequality constraints:

    min. Σ |b - A*x|   subject to   C*x = d  and/or  E*x <= f

Minimizing the sum of the absolute residuals makes the fit robust against
outliers in b. A general LP solver needs this problem rewritten into standard
form, cl1norm takes A and b (and C, d, E, f) directly. It solves small and
medium problems faster than general LP solvers ([Speed](#speed)), in a fixed
workspace without dynamic memory, which makes it ideal for embedded targets.

cl1norm is based on the extremely well done and valuable work of Barrodale
and Roberts: it is a C implementation of their simplex method for the
constrained L1 problem, published as ACM Algorithm 552
([References](#references)).

The core is C99, with a C++ (Eigen) wrapper, a Python package and a MATLAB
interface:

|                   | get it                                                                | solve                                     |
|-------------------|-----------------------------------------------------------------------|-------------------------------------------|
| [Python](#python) | `pip install cl1norm`                                                 | `x = cl1norm.solve(A, b, C, d, E, f)`     |
| [MATLAB](#matlab) | mex file from the [releases](https://github.com/jnz/cl1norm/releases) | `x = cl1norm(A, b, C, d, E, f);`          |
| C                 | add `src/cl1norm.c` to the build                                      | `cl1_solve_double(k, l, m, n, A, b, ...)` |
| C++ (Eigen)       | add `src/cl1norm.c` and `src/cl1norm_eigen.cpp`                       | `cl1_double(A, b, x, &C, &d, &E, &f)`     |

The constraints are optional everywhere. Ready-to-run code for all four is in
[Examples](#examples). After a simple reformulation cl1norm also solves
Chebyshev (L∞, minimax) problems: [Chebyshev (L∞) fit](#chebyshev-l-fit).

License: MIT, see [LICENSE](LICENSE).

Problem and matrix dimensions
-----------------------------

The problem from above in full notation:

$$
\min_{x} \sum_{i=1}^{k} \left| b_i - \sum_{j=1}^{n} A_{ij} x_j \right|
\quad \text{subject to} \quad C x = d, \quad E x \le f
$$

with

$$
A \in \mathbb{R}^{k \times n}, \quad b \in \mathbb{R}^{k}, \qquad
C \in \mathbb{R}^{l \times n}, \quad d \in \mathbb{R}^{l}, \qquad
E \in \mathbb{R}^{m \times n}, \quad f \in \mathbb{R}^{m}, \qquad
x \in \mathbb{R}^{n}
$$

| name  | size            | meaning                                       |                        |
|-------|-----------------|-----------------------------------------------|------------------------|
| **A** | *k* × *n*       | design matrix, one row per observation        | required               |
| **b** | *k* × 1         | observations (e.g. measurements)              | required               |
| **C** | *l* × *n*       | equality constraint matrix                    | optional (*l* = 0)     |
| **d** | *l* × 1         | right-hand side of the equality constraints   | optional (*l* = 0)     |
| **E** | *m* × *n*       | inequality constraint matrix                  | optional (*m* = 0)     |
| **f** | *m* × 1         | upper bounds of the inequality constraints    | optional (*m* = 0)     |
| **x** | *n* × 1         | unknowns, the solution                        | output                 |
| res   | (*k*+*l*+*m*) × 1 | residuals [b - A\*x; d - C\*x; f - E\*x]     | output, optional       |

*k* observations, *n* unknowns, *l* equality and *m* inequality constraints.
The same names are used for the arguments of the C function
`cl1_solve_double(k, l, m, n, ...)` and in the benchmarks below.
Only the residuals of **A** are minimized; the rows of **C** must hold
exactly and the rows of **E** must not be exceeded.

Block view of the sizes:

                  n               1          1
            +-----------+                  +---+
            |           |                  |   |
        k   |     A     |       +---+      | b |   k    A*x ~ b    L1 fit
            |           |       |   |      |   |
            +-----------+       |   |      +---+
        l   |     C     |   *   | x |  n   | d |   l    C*x = d    equality
            +-----------+       |   |      +---+
        m   |     E     |       +---+      | f |   m    E*x <= f   inequality
            +-----------+                  +---+

Speed
-----

### Benchmark: PC

cl1norm compared with other L1 solvers: *k* observations, *n* unknowns, every 7th observation
a gross outlier, *l* equality and *m* inequality constraints. Single
threaded on one P-core of an Intel Raptor Lake i5 CPU, median of repeated runs.

Example: `constr 50×5 l2 m10` is *k* = 50, *n* = 5, *l* = 2, *m* = 10.

Run times in milliseconds (ms):

| problem (k × n)       | cl1norm | HiGHS simplex | HiGHS IPM |  ECOS | Clarabel | statsmodels |
|-----------------------|--------:|--------------:|----------:|------:|---------:|------------:|
| fit 20×2              |  0.0026 |          0.15 |      0.30 | 0.044 |    0.081 |        0.62 |
| fit 50×5              |  0.0074 |          0.39 |      0.73 |  0.18 |     0.27 |        1.20 |
| fit 100×10            |   0.046 |          1.21 |      2.12 |  0.59 |     0.91 |        2.20 |
| fit 200×10            |    0.13 |          2.93 |      4.10 |  1.26 |     2.00 |        3.28 |
| constr 50×5 l2 m10    |  0.0079 |          0.55 |      0.91 |  0.22 |     0.29 |           – |
| constr 100×10 l3 m20  |   0.061 |          1.58 |      2.50 |  0.80 |     0.98 |           – |
| fit 1000×5            |    0.66 |          27.6 |      16.4 |  5.14 |     6.24 |        3.50 |
| fit 10000×5           |    46.9 |          1985 |       270 |  64.7 |     81.8 |        13.3 |
| fit 1000×20           |    2.72 |          54.5 |      49.6 |  17.7 |     23.8 |        11.3 |
| fit 10000×20          |     108 |          3713 |       896 |   278 |      330 |        29.1 |
| constr 2000×10 l3 m20 |    3.92 |           117 |      61.7 |  18.2 |     22.9 |           – |

* HiGHS 1.16, ECOS 2.0, Clarabel 0.11, statsmodels 0.15.
* For small and medium problems cl1norm is faster than the
  fastest general LP solver (run time grows approx. with k² though).
  This matches the classic result of Portnoy and Koenker (1997, see
  [References](#references)) that the Barrodale-Roberts simplex is hard to
  beat up to a few thousand observations, and interior point methods win for
  large problems.

### Benchmark: Python

What a Python user gets: the whole call from numpy arrays to the solution,
including the formulation of the LP for the other packages. Same problems and
CPU as above, run times in milliseconds (ms):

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

### Benchmark: Embedded ARM Cortex-M4F

The same benchmark on an STM32F429 (ARM Cortex-M4F with single precision FPU, 180
MHz, flash with ART accelerator), arm-none-eabi-gcc 14.3 `-O2`.  `double` is
soft-float on this core, `float` runs on the FPU. ECOS is the only solver of
the PC benchmark that runs on this MCU (but still requires dynamic memory allocation
with `malloc()`).
cl1norm solves all problems in a fixed workspace whose size is known at compile
time, 27 KB for the largest one (200×10, double), 15 KB in float.

Run times in milliseconds (ms):

| problem (k × n)      | iterations | cl1norm float      | cl1norm double      | ECOS double      |
|----------------------|-----------:|-------------------:|--------------------:|-----------------:|
| fit 20×2             |          4 |               0.12 |                 1.0 |               83 |
| fit 50×5             |         12 |               0.95 |                10.0 |              371 |
| fit 100×5            |         16 |               2.70 |                27.8 |    out of memory |
| fit 100×10           |         31 |               5.84 |                65.4 |    out of memory |
| fit 200×10           |         44 |               17.0 |                 187 |    out of memory |
| constr 50×5 l2 m10   |         10 |               0.91 |                9.14 |              442 |
| constr 100×10 l3 m20 |         34 |               7.72 |                83.3 |    out of memory |

* RAM: cl1norm needs only the workspace of `CL1_WORK_LEN`/`CL1_IWORK_LEN`,
  e.g. 1.5 KB (double) or 0.9 KB (float) for 20×2, and no heap.
* Stack: less than 0.5 KB.
* Flash (`.text`): 3.9 KB for `float` only (`CL1_NO_DOUBLE`) at `-O2`.  ECOS
  takes 32 KB, plus `malloc()` and more of libgcc and libm.

Source files
------------

The solver is a `.c` core with optional wrappers on top. Pick what you need:

| file                    | what it is                                         | needed for     |
|-------------------------|----------------------------------------------------|----------------|
| `src/cl1norm.h`         | C interface                                        | everyone       |
| `src/cl1norm.c`         | the solver, one compilation unit                   | everyone       |
| `src/cl1norm_impl.inc`  | solver kernel, included by `cl1norm.c` (do not compile it separately) | everyone |
| `src/cl1norm_eigen.h`   | C++ interface for Eigen                            | C++/Eigen      |
| `src/cl1norm_eigen.cpp` | C++ wrapper                                        | C++/Eigen      |
| `src/cl1norm_mex.c`     | MATLAB gateway                                     | MATLAB         |
| `src/cl1norm_linf.m`    | Chebyshev (L∞) fit, calls the mex file             | MATLAB         |
| `python/cl1norm/`       | Python package (C extension + numpy wrapper)       | Python         |


MATLAB
------

![cl1norm in the MATLAB console](doc/cl1example.gif?raw=1)

### Download or re-build the mex file

Pre-compiled binaries for Linux (`.mexa64`), Windows (`.mexw64`) and macOS on
Apple silicon (`.mexmaca64`) are attached to the
[releases](https://github.com/jnz/cl1norm/releases). They are built with
MATLAB R2023b and work with R2023b and later. Put the file for your platform
on the MATLAB path, and `cl1norm_linf.m` (also attached, or from `src/`) for
the [Chebyshev (L∞) fit](#chebyshev-l-fit).

On macOS, a downloaded mex file is blocked by Gatekeeper until the quarantine
flag is removed:

    xattr -d com.apple.quarantine cl1norm.mexmaca64

To re-build from source, type in the MATLAB console (in the repository root):

    mex -O -output cl1norm src/cl1norm_mex.c src/cl1norm.c

The sources are C99. Older MATLAB releases on Linux pass `-ansi` to gcc; if the
build complains, add `CFLAGS='$CFLAGS -std=c99'` to the `mex` command.

On Linux the following script might help to compile the .mex file:

    ./mexcompile_linux.sh

### Details on the cl1norm(...) MATLAB command

    Usage: [x, res, info] = cl1norm(A, B, C, D, E, F, tol, maxiter);

    Input: A, B, C (optional), D (optional), E (optional), F (optional),
    tolerance (optional), maxiter (optional).
    A*x = B, C*x = D, E*x <= F
    C and D can be empty matrices [] and/or E and F can be empty matrices [].
    tolerance: A small positive tolerance. Default: 2e-11.
    maxiter: Maximum number of iterations for the algorithm.
    Output: x, residuals (optional), simplexinfo (optional)
    simplexinfo(1): 0 - optimal solution found. >=1 no solution found.
    simplexinfo(2): Minimum sum of absolute values of the residuals.
    simplexinfo(3): Number of simplex iterations.

    Usage: [x, res, info] = cl1norm_linf(A, B, C, D, E, F, tol, maxiter);

    The same arguments and outputs, but minimizes max(abs(B - A*x)) (the
    Chebyshev fit); info(2) is this minimum. Needs src/cl1norm_linf.m.

Python
------

    pip install cl1norm

Pre-compiled wheels (CPython 3.11 and later, one stable-ABI wheel per
platform) exist for Linux x86_64 and aarch64, Raspberry Pi OS 64-bit and
32-bit, Windows (64- and 32-bit) and macOS (Intel and Apple silicon). numpy
is the only dependency. Elsewhere (e.g. a Pi Zero/1) pip builds the package
from source, which needs a C compiler. From a checkout of this repository:
`pip install .`

On a Raspberry Pi (Raspberry Pi OS 64-bit, or 32-bit on a Pi 2 and newer)
pip installs into a virtual environment. PyPI has no numpy for 32-bit ARM,
so take numpy from apt there (works on 64-bit too):

    sudo apt install python3-numpy
    python3 -m venv --system-site-packages ~/venv
    ~/venv/bin/pip install cl1norm

    import cl1norm

    x = cl1norm.solve(A, b)                          # min sum(|b - A @ x|)
    x = cl1norm.solve(A, b, C, d, E, f)              # C @ x = d, E @ x <= f
    r = cl1norm.solve(A, b, full_output=True)        # r.x, r.residuals, r.error,
                                                     # r.iterations, r.status
    x = cl1norm.solve_linf(A, b, C, d, E, f)         # min max(|b - A @ x|)

* `C`/`d` and `E`/`f` are optional (`None`), and come in pairs. A single
  constraint can be a 1-D row and a scalar: `C=[1, 0], d=1.2`.
* Keyword-only options: `tol` and `maxiter` (`None`: the defaults, as in C).
* float32 inputs (all of them) are solved in single precision, everything
  else in double precision.
* If no optimal solution is found (infeasible constraints, rounding errors,
  iteration limit), `cl1norm.SolverError` is raised; its `result` attribute
  holds the attempt. This includes a result that fails the check against the
  input data (see [C environment](#c-environment)). Inconsistent shapes or
  NaN/Inf raise `ValueError`.
* The GIL is released while solving, so threads can solve in parallel.
* The call overhead of the Python layer is about 4 µs (mostly the numpy input
  checks).

The tests of the package: `pip install .[test]` and `pytest python/tests`.

C++ environment
---------------

The function can be used in a C++ program with the Eigen math library
(link: https://eigen.tuxfamily.org/). Include `cl1norm_eigen.h` and add
`cl1norm.c` and `cl1norm_eigen.cpp` to the build. Only the `Eigen/Core`
module is required, `cl1norm_eigen.h` does not pull in any decomposition
module.

For `double` and `float` the following functions can be used:

    cl1_result_t cl1_double(const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& A,
                            const Eigen::Matrix<double, Eigen::Dynamic, 1>& B,
                            Eigen::Matrix<double, Eigen::Dynamic, 1>& X,
                            const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>* C = NULL,
                            const Eigen::Matrix<double, Eigen::Dynamic, 1>* D = NULL,
                            const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>* E = NULL,
                            const Eigen::Matrix<double, Eigen::Dynamic, 1>* F = NULL,
                            double tolerance = 0,
                            int maxiter = 0,
                            Eigen::Matrix<double, Eigen::Dynamic, 1>* residuals = NULL);

    cl1_result_t cl1_float(...); /* same, with float */

* The optional inputs `C`, `D`, `E`, `F` are passed as pointers and can be
  `NULL` (C/D and E/F only count in pairs).
* `tolerance <= 0` selects the default (`CL1_DEFAULT_TOLERANCE` = 2e-11 for
  double, `CL1_DEFAULT_TOLERANCE_FLOAT` = 1e-5 for float), `maxiter <= 0`
  selects 10\*(k+l+m).
* `X` is resized to *n*. `residuals`, if given, receives
  [b - A\*x; d - C\*x; f - E\*x] (*k*+*l*+*m* values).
* Returns `CL1_OPT_SOL_FOUND` (0) on success and `CL1_MATRIX_DIM_INVALID` if
  the dimensions do not match; all return codes are listed in `cl1norm.h`.
* The wrapper allocates the workspace on the heap (`std::vector`). For a
  heap-free build use the C interface.
* Eigen 5 requires at least C++14 (`-std=c++14`).


C environment
-------------

The solver core is C99 without dynamic memory allocation and without
dependencies. Just add `cl1norm.c` to the build (keep `cl1norm_impl.inc` next to it) and
include `cl1norm.h`:

    cl1_result_t cl1_solve_double(int k, int l, int m, int n,
                                  const double *A, const double *b,  /* k x n, k */
                                  const double *C, const double *d,  /* l x n, l (NULL if l == 0) */
                                  const double *E, const double *f,  /* m x n, m (NULL if m == 0) */
                                  cl1_layout_t layout,               /* CL1_COL_MAJOR or CL1_ROW_MAJOR */
                                  double tolerance, int max_iter,    /* <= 0: defaults */
                                  double *x, double *res,            /* res may be NULL */
                                  double *error, int *iterations,    /* may be NULL */
                                  double *work, size_t work_len,
                                  int *iwork, size_t iwork_len);

    cl1_result_t cl1_solve_float(...); /* same, with float */

The inputs are not modified. The caller provides the workspace, and its size
macros are compile time constants, so everything can be allocated statically.
A row-major C array works directly:

    const double A[K][N] = { ... };
    const double b[K]    = { ... };
    static double work[CL1_WORK_LEN(K, 0, 0, N)];
    static int    iwork[CL1_IWORK_LEN(K, 0, 0, N)];
    double x[N];

    cl1_result_t r = cl1_solve_double(K, 0, 0, N, &A[0][0], b,
                                      NULL, NULL, NULL, NULL, CL1_ROW_MAJOR,
                                      0, 0, x, NULL, NULL, NULL,
                                      work, CL1_WORK_LEN(K, 0, 0, N),
                                      iwork, CL1_IWORK_LEN(K, 0, 0, N));

All parameters and return codes: see `cl1norm.h`.

Before an optimal result is returned, it is checked against the input data:
the residuals are recomputed from **A**, **b**, **C**, **d**, **E**, **f**
and must agree with the reported residuals and error, and the constraints must
hold, within a loose relative tolerance. Rounding errors that build up in the
tableau (mostly in float) can otherwise end in a wrong **x** that is still
reported as optimal; such a result is returned as `CL1_ROUNDING_ERRORS`
instead. The check costs about one simplex iteration. The MATLAB, Python and
C++ interfaces get it as well, the low level interface does not.

Compile time options for `cl1norm.c`:

* `CL1_NO_FLOAT` / `CL1_NO_DOUBLE`: leave out the variant not needed
  (saves flash on embedded targets).
* `NDEBUG`: removes the internal array bounds check. Recommended for
  production builds.
* `CL1_BOUNDS_ERROR(line, row, col)`: called when the bounds check trips.
  Defaults to `printf()`, can be re-routed.
* `CL1_FLOAT_DOUBLE_ACCUMULATOR`: the float solver sums in `double`
  internally. Off by default: no measurable gain in accuracy, but slower on FPUs without double support (Cortex-M4F: 10-36 %).
* `CL1_NO_RESULT_CHECK`: leaves out the result check of `cl1_solve_*()`.
  `CL1_RESULT_CHECK_TOLERANCE` (1e-5) and `CL1_RESULT_CHECK_TOLERANCE_FLOAT`
  (1e-2) set its relative tolerance.

### Low level interface

`cl1_c_double()` / `cl1_c_float()` take the packed tableau and the parameters
in the conventions of Algorithm 552. They return what the solver ends with,
without the result check of `cl1_solve_*()`.

    void cl1_c_double(int k, int l, int m, int n,
                      int klmd, int klm2d, int nklmd, int n2d, double *q,
                      int *kode, double toler, int *iter, double *x,
                      double *res, double *error, double *cu, int *iu, int *s);

    void cl1_c_float(...); /* same, with float */

The caller provides every array, the workspace included. The parameters are
documented in `cl1norm.h`.

The **A**, **b**, **C**, **d**, **E** and **f** matrices are collected in a
single column-major **q** matrix with
`klm2d` rows and `n2d` columns:

        A b
    q = C d
        E f

Tests
-----

A unit test suite with a gcov code coverage report is in the `test/` folder:

    cd test
    make              # build and run all tests
    make coverage     # same, plus a coverage report in test/coverage/

Examples
--------

All examples fit a straight line y = x<sub>1</sub> + x<sub>2</sub>·t to
eight measurements, one of which (the 5th) is a gross outlier. The L1 fit
ignores the outlier and finds the exact line y = 1 + 0.5·t, least squares would
be pulled away to y = 1.5 + 0.571·t.

The code is also in the [`examples/`](examples) folder: `make -C examples`
builds and runs the C and C++ examples, `python examples/example.py` runs
the Python example. The CI checks that the code and the output shown here
match these files.

### MATLAB

<!-- examples/example.m -->
```matlab
% fit y = x(1) + x(2)*t, the 5th measurement is an outlier
t = (0:7)';
y = [1.0 1.5 2.0 2.5 9.0 3.5 4.0 4.5]';
A = [ones(size(t)) t];             % k x n = 8 x 2

x_l1 = cl1norm(A, y)               % [1.0; 0.5]
x_l2 = A \ y                       % least squares: [1.5; 0.571]

plot(t, y, 'o', t, A*x_l1, '-', t, A*x_l2, '--');
legend('measurements', 'L1 (cl1norm)', 'least squares');

% with constraints: offset fixed to 1.2 (C*x = d), slope at most 0.4 (E*x <= f)
[x, res, info] = cl1norm(A, y, [1 0], 1.2, [0 1], 0.4);
% x = [1.2; 0.4], res = [y - A*x; d - C*x; f - E*x], info(1) == 0: optimal
```

### Python

<!-- examples/example.py -->
```python
import numpy as np
import cl1norm

# fit y = x[0] + x[1]*t, the 5th measurement is an outlier
t = np.arange(8.0)
y = np.array([1.0, 1.5, 2.0, 2.5, 9.0, 3.5, 4.0, 4.5])
A = np.column_stack([np.ones_like(t), t])      # k x n = 8 x 2

x = cl1norm.solve(A, y)
print("L1:           ", x)
print("least squares:", np.linalg.lstsq(A, y, rcond=None)[0])

# with constraints: offset fixed to 1.2 (C @ x = d), slope at most 0.4 (E @ x <= f)
r = cl1norm.solve(A, y, C=[1, 0], d=1.2, E=[0, 1], f=0.4, full_output=True)
print("constrained:  ", r.x, f"sum |res| = {r.error:g},", r.message)
```

```
$ python examples/example.py
L1:            [1.  0.5]
least squares: [1.5        0.57142857]
constrained:   [1.2 0.4] sum |res| = 7.8, optimal solution found
```

### C

Static workspace, no heap, a row-major C array is used directly:

<!-- examples/example.c -->
```c
#include <stdio.h>
#include "cl1norm.h"

#define K 8 /* observations */
#define N 2 /* unknowns: offset and slope */

int main(void)
{
    /* fit y = x0 + x1*t, the 5th measurement is an outlier */
    const double A[K][N] = { {1, 0}, {1, 1}, {1, 2}, {1, 3},
                             {1, 4}, {1, 5}, {1, 6}, {1, 7} };
    const double b[K]    = { 1.0, 1.5, 2.0, 2.5, 9.0, 3.5, 4.0, 4.5 };

    static double work[CL1_WORK_LEN(K, 0, 0, N)];
    static int    iwork[CL1_IWORK_LEN(K, 0, 0, N)];
    double x[N], res[K], error;

    cl1_result_t r = cl1_solve_double(K, 0, 0, N, &A[0][0], b,
                                      NULL, NULL, NULL, NULL, CL1_ROW_MAJOR,
                                      0, 0, x, res, &error, NULL,
                                      work, CL1_WORK_LEN(K, 0, 0, N),
                                      iwork, CL1_IWORK_LEN(K, 0, 0, N));
    if (r != CL1_OPT_SOL_FOUND)
    {
        printf("cl1_solve_double failed: %d\n", (int)r);
        return 1;
    }
    printf("x = [%g, %g], sum |res| = %g\n", x[0], x[1], error);
    printf("residual of the outlier: %g\n", res[4]);
    return 0;
}
```

```
$ cc -std=c99 -O2 -Isrc examples/example.c src/cl1norm.c -o example && ./example
x = [1, 0.5], sum |res| = 6
residual of the outlier: 6
```

### C++ (Eigen)

The same fit with an equality and an inequality constraint. The Eigen wrapper
checks the dimensions and allocates the workspace:

<!-- examples/example_eigen.cpp -->
```cpp
#include <iostream>
#include <Eigen/Core>
#include "cl1norm_eigen.h"

int main()
{
    // fit y = x0 + x1*t, the 5th measurement is an outlier
    Eigen::VectorXd t = Eigen::VectorXd::LinSpaced(8, 0.0, 7.0);
    Eigen::MatrixXd A(8, 2);
    A.col(0).setOnes();
    A.col(1) = t;
    Eigen::VectorXd b(8);
    b << 1.0, 1.5, 2.0, 2.5, 9.0, 3.5, 4.0, 4.5;

    // equality constraint C*x = d: the line passes through (t, y) = (0, 1.2)
    Eigen::MatrixXd C(1, 2);
    C << 1, 0;
    Eigen::VectorXd d(1);
    d << 1.2;

    // inequality constraint E*x <= f: slope at most 0.4
    Eigen::MatrixXd E(1, 2);
    E << 0, 1;
    Eigen::VectorXd f(1);
    f << 0.4;

    Eigen::VectorXd x, res;
    cl1_result_t r = cl1_double(A, b, x, &C, &d, &E, &f,
                                0, 0, &res); // default tolerance and maxiter
    if (r != CL1_OPT_SOL_FOUND)
    {
        std::cerr << "cl1_double failed: " << r << "\n";
        return 1;
    }
    std::cout << "x = " << x.transpose() << "\n";
    std::cout << "residuals b - A*x: " << res.head(8).transpose() << "\n";
    return 0;
}
```

```
$ cc  -std=c99   -O2 -c src/cl1norm.c
$ c++ -std=c++14 -O2 -Isrc -I/usr/include/eigen3 examples/example_eigen.cpp src/cl1norm_eigen.cpp cl1norm.o -o example
$ ./example
x = 1.2 0.4
residuals b - A*x: -0.2 -0.1    0  0.1  6.2  0.3  0.4  0.5
```

Chebyshev (L∞) fit
------------------

The minimax fit minimizes the largest residual instead of the sum:

$$
\min_{x} \max_{i} \left| b_i - \sum_{j=1}^{n} A_{ij} x_j \right|
$$

`cl1norm.solve_linf` (Python) and `cl1norm_linf.m` (MATLAB) solve it, with
the arguments and outputs of `cl1norm.solve` and `cl1norm`, constraints
included; the error they report is the maximum instead of the sum. In C, the
problem is set up by hand, as an L1 problem in z = [x; *t*]: minimize |*t*|
subject to -*t* ≤ b - A\*x ≤ *t*:

                    n      1
               +--------+----+
         1     |   0    |  1 |  * z  ~   0      minimize |t|
               +--------+----+
         k     |   A    | -1 |  * z  <=  b       A*x - t <=  b
               +--------+----+
         k     |  -A    | -1 |  * z  <= -b      -A*x - t <= -b
               +--------+----+
                 "A" (1 row, b = 0) and "E" (2k rows, f = [b; -b])

Constraints of the original problem get a zero column for *t*. The workspace
is `CL1_WORK_LEN(1, l, 2*k + m, n + 1)`. Unlike L1, a single outlier
determines the whole fit.

The examples fit a cubic polynomial to exp(z) at 51 points in [0, 1] (the
test problem of Algorithm 495, see [References](#references)).

### Python

<!-- examples/linf.py -->
```python
import numpy as np
import cl1norm

# approximate exp(z) on [0, 1] by a cubic polynomial, 51 points
z = np.linspace(0.0, 1.0, 51)
A = np.vander(z, 4, increasing=True)                 # 1, z, z^2, z^3
b = np.exp(z)

r = cl1norm.solve_linf(A, b, full_output=True)       # min max(|b - A @ x|)
print("Linf:  ", np.round(r.x, 6), f"max error {r.error:.4e}")

x2 = np.linalg.lstsq(A, b, rcond=None)[0]
print("L2:    ", np.round(x2, 6), f"max error {np.abs(b - A @ x2).max():.4e}")

# with a constraint: exact at z = 0, i.e. p(0) = x[0] = 1
r = cl1norm.solve_linf(A, b, C=[1, 0, 0, 0], d=1.0, full_output=True)
print("p(0)=1:", np.round(r.x, 6), f"max error {r.error:.4e}")
```

```
$ python examples/linf.py
Linf:   [0.999456 1.016609 0.421677 0.279996] max error 5.4415e-04
L2:     [0.999165 1.017816 0.421606 0.27877 ] max error 9.2485e-04
p(0)=1: [1.       1.012036 0.430982 0.274636] max error 6.2822e-04
```

### C

<!-- examples/linf.c -->
```c
#include <math.h>
#include <stdio.h>
#include "cl1norm.h"

#define K  51     /* points */
#define N  4      /* unknowns: cubic polynomial */
#define NZ (N + 1) /* unknowns of the L1 problem: x and t */

int main(void)
{
    /* approximate exp(z) on [0, 1] by a cubic polynomial: A*x ~ b */
    static double A[K][N], b[K];

    /* L1 problem in [x; t]: minimize |t| subject to
       A*x - t <= b  and  -A*x - t <= -b */
    static const double obj[1][NZ] = { { 0, 0, 0, 0, 1 } };
    static const double zero[1]    = { 0 };
    static double E[2 * K][NZ], f[2 * K];

    static double work[CL1_WORK_LEN(1, 0, 2 * K, NZ)];
    static int    iwork[CL1_IWORK_LEN(1, 0, 2 * K, NZ)];
    double xt[NZ];
    int i, j;

    for (i = 0; i < K; i++)
    {
        const double z = i / (double)(K - 1);
        double p = 1.0;
        for (j = 0; j < N; j++)
        {
            A[i][j] = p;
            p *= z;
        }
        b[i] = exp(z);
    }

    for (i = 0; i < K; i++)
    {
        for (j = 0; j < N; j++)
        {
            E[i][j]     =  A[i][j];
            E[K + i][j] = -A[i][j];
        }
        E[i][N]     = -1.0;
        E[K + i][N] = -1.0;
        f[i]        =  b[i];
        f[K + i]    = -b[i];
    }

    if (cl1_solve_double(1, 0, 2 * K, NZ, &obj[0][0], zero,
                         NULL, NULL, &E[0][0], f, CL1_ROW_MAJOR,
                         0, 0, xt, NULL, NULL, NULL,
                         work, CL1_WORK_LEN(1, 0, 2 * K, NZ),
                         iwork, CL1_IWORK_LEN(1, 0, 2 * K, NZ)) != CL1_OPT_SOL_FOUND)
    {
        printf("cl1_solve_double failed\n");
        return 1;
    }
    printf("p(z) = %.6f + %.6f z + %.6f z^2 + %.6f z^3\n",
           xt[0], xt[1], xt[2], xt[3]);
    printf("max |exp(z) - p(z)| = %.4e\n", xt[N]);
    return 0;
}
```

```
$ cc -std=c99 -O2 -Isrc examples/linf.c src/cl1norm.c -lm -o linf && ./linf
p(z) = 0.999456 + 1.016609 z + 0.421677 z^2 + 0.279996 z^3
max |exp(z) - p(z)| = 5.4415e-04
```

### MATLAB

<!-- examples/linf.m -->
```matlab
% approximate exp(z) on [0, 1] by a cubic polynomial, 51 points
z = linspace(0, 1, 51)';
A = [ones(size(z)) z z.^2 z.^3];   % k x n = 51 x 4
b = exp(z);

% minimize max(|b - A*x|): src/cl1norm_linf.m, next to the cl1norm mex file
[x, res, info] = cl1norm_linf(A, b);
x                                  % [0.999456; 1.016609; 0.421677; 0.279996]
maxerr = info(2)                   % 5.4415e-04

% with a constraint: exact at z = 0, i.e. p(0) = x(1) = 1
x0 = cl1norm_linf(A, b, [1 0 0 0], 1)  % [1; 1.012036; 0.430982; 0.274636]
```

References
----------

cl1norm implements the method of Barrodale and Roberts, published as
Algorithm 552:

    I. Barrodale and F. D. K. Roberts. 1980.
    Algorithm 552:
    Solution of the Constrained L1 Linear Approximation Problem [F4].
    ACM Trans. Math. Softw. 6, 2 (June 1980), 231-235.
    https://doi.org/10.1145/355887.355896

The algorithm is derived in:

    I. Barrodale and F. D. K. Roberts. 1978.
    An Efficient Algorithm for Discrete l1 Linear Approximation
    with Linear Constraints.
    SIAM J. Numer. Anal. 15, 3 (June 1978), 603-611.
    https://doi.org/10.1137/0715040

and goes back to the unconstrained version in:

    I. Barrodale and F. D. K. Roberts. 1973.
    An Improved Algorithm for Discrete l1 Linear Approximation.
    SIAM J. Numer. Anal. 10, 5 (October 1973), 839-848.
    https://doi.org/10.1137/0710069

The specialized method for Chebyshev (L∞) problems without constraints (see
[Chebyshev (L∞) fit](#chebyshev-l-fit)):

    I. Barrodale and C. Phillips. 1975.
    Algorithm 495:
    Solution of an Overdetermined System of Linear Equations in the
    Chebychev Norm [F4].
    ACM Trans. Math. Softw. 1, 3 (September 1975), 264-270.
    https://doi.org/10.1145/355644.355651

Simplex versus interior point methods for L1 problems (see [Speed](#speed)):

    S. Portnoy and R. Koenker. 1997.
    The Gaussian Hare and the Laplacian Tortoise: Computability of
    Squared-Error versus Absolute-Error Estimators.
    Statistical Science 12, 4 (1997), 279-300.
    https://doi.org/10.1214/ss/1030037960
