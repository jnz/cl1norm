CL1NORM: Simplex L1 Solver Function
===================================

[![tests](https://github.com/jnz/cl1norm/actions/workflows/tests.yml/badge.svg)](https://github.com/jnz/cl1norm/actions/workflows/tests.yml)
[![codecov](https://codecov.io/gh/jnz/cl1norm/branch/main/graph/badge.svg)](https://codecov.io/gh/jnz/cl1norm)
[![PyPI](https://img.shields.io/pypi/v/cl1norm)](https://pypi.org/project/cl1norm/)
[![C99](https://img.shields.io/badge/language-C99-blue)](src/cl1norm.h)

cl1norm solves A\*x = b in the L1 sense instead of least squares, optionally
with linear equality and inequality constraints:

    min. Σ |b - A*x|   subject to   C*x = d  and/or  E*x <= f

![Outliers pull the least squares line away, the L1 fit of cl1norm stays on the data](doc/l1_vs_l2.gif)

* **Probably the fastest solver for small and medium problems.** Up to a few
  thousand observations (size of *b* vector) it is 5-25 times faster than the fastest general
  solvers (HiGHS, ECOS, Clarabel), also for Python solvers:
  `scipy.optimize.linprog`, scikit-learn, statsmodels, CVXPY. See [benchmarks](#speed).
  From about ten thousand observations and higher other solvers are becoming faster.
* **Ideal for embedded targets, and likely the best L1 solver there.** C99, no
  `malloc()`, under 5 KB of flash (float) and less than 0.5 KB of stack. See
  [embedded benchmark](#benchmark-embedded-arm-cortex-m4f).
* Can also solve **Chebyshev (L∞ / Linfinity)** problems.

cl1norm is based on the extremely well done and valuable work of Barrodale
and Roberts: it is a C implementation of their simplex method for the
constrained L1 problem, published as ACM Algorithm 552 as FORTRAN code
([see references](#references)).
cl1norm is the solver I've used for my "Simplex Kalman-Filter" in my dissertation ([References](#references)).

The core is C99, with a C++ (Eigen) wrapper, a Python package and a
MATLAB/Octave interface:

|                   | Installation                                                          | How to solve                              |
|-------------------|-----------------------------------------------------------------------|-------------------------------------------|
| [Python](#python) | `pip install cl1norm`                                                 | `x = cl1norm.solve(A, b, C, d, E, f)`     |
| [MATLAB](#matlab) | mex file from the [releases](https://github.com/jnz/cl1norm/releases) | `x = cl1norm(A, b, C, d, E, f);`          |
| [Octave](#octave) | package from the [releases](https://github.com/jnz/cl1norm/releases)  | `x = cl1norm(A, b, C, d, E, f);`          |
| C                 | add `src/cl1norm.c` to the build                                      | `cl1_solve_double(k, l, m, n, A, b, ...)` |
| C++ (Eigen)       | add `src/cl1norm.c` and `src/cl1norm_eigen.cpp`                       | `cl1_double(A, b, x, &C, &d, &E, &f)`     |

Problem and matrix dimensions
-----------------------------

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

Block view:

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

cl1norm compared with other L1 solvers: *k* observations, *n* unknowns, every
7th observation a gross outlier, *l* equality and *m* inequality constraints.
Single threaded on one P-core of an Intel Raptor Lake i5 CPU on Linux, median
of repeated runs.

Example: `constr 50×5 l2 m10` is *k* = 50, *n* = 5, *l* = 2, *m* = 10.

| problem (k × n)       | cl1norm [ms] | HiGHS simplex [ms] | HiGHS IPM [ms] |  ECOS [ms] | Clarabel [ms] | statsmodels [ms] |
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
  other solvers (run time grows approx. with k² though).
  This matches the results of Portnoy and Koenker (1997, see
  [References](#references)) that the Barrodale-Roberts simplex is hard to
  beat up to a few thousand observations, and other methods win for
  larger problems.

### Benchmark: Python

| problem (k × n)        | cl1norm [ms] | linprog [ms] | sklearn [ms] | statsmodels [ms] | CVXPY [ms] |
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

* scipy 1.18, scikit-learn 1.9, statsmodels 0.15, CVXPY 1.9, HiGHS 1.16

### Benchmark: Embedded ARM Cortex-M4F

The same benchmarks on an STM32F429 (ARM Cortex-M4F with single precision FPU, 180
MHz, flash with ART accelerator), arm-none-eabi-gcc 14.3 `-O2`.  `double` is
soft-float on this core, `float` runs on the FPU. ECOS is the only solver of
the PC benchmark that runs on this MCU (but still requires dynamic memory allocation
with `malloc()`).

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

Source files
------------

The solver is just a `.c` core with optional wrappers:

| file                    | what it is                                    | needed for     |
|-------------------------|-----------------------------------------------|----------------|
| `src/cl1norm.h`         | C interface                                   | everyone       |
| `src/cl1norm.c`         | the solver                                    | everyone       |
| `src/cl1norm_impl.inc`  | solver kernel, included by `cl1norm.c` (do not compile it separately) | everyone |
| `src/cl1norm_eigen.h`   | C++ interface for Eigen                       | C++/Eigen      |
| `src/cl1norm_eigen.cpp` | C++ Eigen wrapper                             | C++/Eigen      |
| `src/cl1norm_mex.c`     | MATLAB/Octave gateway                         | MATLAB, Octave |
| `src/cl1norm.m`         | help text of the mex file (`help cl1norm`)    | MATLAB, Octave |
| `src/cl1norm_linf.m`    | Chebyshev (L∞) fit, calls the mex file        | MATLAB, Octave |
| `octave/`               | Octave package (`make_pkg.sh`)                | Octave         |
| `python/cl1norm/`       | Python package (C extension + numpy wrapper)  | Python         |

MATLAB
------

![cl1norm in the MATLAB console](doc/cl1example.gif?raw=1)

### Download or re-build the mex file

Pre-compiled binaries for Linux (`.mexa64`), Windows (`.mexw64`) and macOS on
Apple silicon (`.mexmaca64`) are attached to the
[releases](https://github.com/jnz/cl1norm/releases). Built with
MATLAB R2023b and work with R2023b and later.

Put `cl1norm.m` from the release in the same folder as the mex file: it holds
the help text (`help cl1norm`), MATLAB runs the mex file in its place. Without
the mex file in that folder, `cl1norm` stops with an error that says so.

On macOS, a downloaded mex file is blocked by Gatekeeper until the quarantine
flag is removed:

    xattr -d com.apple.quarantine cl1norm.mexmaca64

To re-build from source, type in the MATLAB console (in the repository root):

    mex -O -output cl1norm src/cl1norm_mex.c src/cl1norm.c

On Linux the following script can be useful to compile the .mex file:

    ./mexcompile_linux.sh

Octave
------

The Octave package is attached to the
[releases](https://github.com/jnz/cl1norm/releases). In the Octave console:

    pkg install https://github.com/jnz/cl1norm/releases/latest/download/cl1norm-octave.tar.gz
    pkg load cl1norm

`pkg install` compiles the mex module with Octave's `mkoctfile`, so there is
no binary per Octave release (the `.mexa64` file from MATLAB does not load in
Octave). Linux distributions ship `mkoctfile` in a separate package
(`octave-dev` or `liboctave-dev` on Debian/Ubuntu). If your Octave cannot
install from a URL, download `cl1norm-octave.tar.gz` and run
`pkg install cl1norm-octave.tar.gz`.

`cl1norm` and `cl1norm_linf` are the same as in MATLAB, so the MATLAB examples
below also work in Octave. CI installs the package and runs the tests and
examples in Octave 6.4 and 8.4 on Linux.

To make the package from the repository, or to build the mex module without
a package (in the repository root):

    octave/make_pkg.sh          # build/octave/cl1norm-octave.tar.gz
    mkoctfile --mex -o cl1norm src/cl1norm_mex.c src/cl1norm.c

Python
------

    pip install cl1norm

![pip install cl1norm and a first fit in the Python console](doc/python_quickstart.gif)

Pre-compiled wheels (CPython 3.11 and later) exist for Linux x86_64 and
aarch64, Raspberry Pi OS, Windows (64- and 32-bit) and macOS (Intel and Apple
silicon). numpy is the only dependency.
Elsewhere pip builds the package
from source, which needs a C compiler. From a checkout of this repository:
`pip install .`

    import cl1norm

    x = cl1norm.solve(A, b)                          # min sum(|b - A @ x|)
    x = cl1norm.solve(A, b, C, d, E, f)              # C @ x = d, E @ x <= f
    r = cl1norm.solve(A, b, full_output=True)        # r.x, r.residuals, r.error,
                                                     # r.iterations, r.status
    x = cl1norm.solve_linf(A, b, C, d, E, f)         # min max(|b - A @ x|)

* `C`/`d` and `E`/`f` are optional (`None`), and come in pairs. A single
  constraint can be a 1-D row and a scalar: `C=[1, 0], d=1.2`.
* If no optimal solution is found (infeasible constraints, rounding errors,
  iteration limit), `cl1norm.SolverError` is raised. Inconsistent shapes or
  NaN/Inf raise `ValueError`, except `inf` in `f` (no upper bound).
* The GIL is released while solving, so threads can solve in parallel.
* The call overhead of the Python layer is about 4 µs (mostly the numpy input
  checks).

C++ environment
---------------

The function can be used in a C++ program with the Eigen math library
(link: https://eigen.tuxfamily.org/). Include `cl1norm_eigen.h` and add
`cl1norm.c` and `cl1norm_eigen.cpp` to the build. Only the `Eigen/Core`
module is required.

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
* Returns `CL1_OPT_SOL_FOUND` (0) on success and `CL1_MATRIX_DIM_INVALID` if
  the dimensions do not match.
* The C++ wrapper allocates the workspace on the heap.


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

The caller provides the workspace, and its size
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
be sabotaged by the outlier.

### MATLAB / Octave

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

Chebyshev (L∞) convenience helper functions
-------------------------------------------

The minimax fit minimizes the largest residual instead of the sum:

$$
\min_{x} \max_{i} \left| b_i - \sum_{j=1}^{n} A_{ij} x_j \right|
$$

This can be solved as L1 problem with cl1norm. `cl1norm.solve_linf` (Python)
and `cl1norm_linf.m` (MATLAB) are convenience wrappers around cl1norm. The
error they report is the maximum instead of the sum.

In C there are no helper functions, the problem must be set up by hand, as an
L1 problem in z = [x; *t*]: minimize |*t*| subject to -*t* ≤ b - A\*x ≤ *t*:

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

### MATLAB / Octave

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

The Simplex Kalman filter, built on cl1norm (in German):

    J. Zwiener. 2019.
    Robuste Zustandsschätzung zur Navigation und Regelung autonomer und
    bemannter Multikopter mit verteilten Sensoren.
    Dissertation, Technische Universität Darmstadt.
    https://doi.org/10.25534/tuprints-00011668

Simplex versus interior point methods for L1 problems (see [Speed](#speed)):

    S. Portnoy and R. Koenker. 1997.
    The Gaussian Hare and the Laplacian Tortoise: Computability of
    Squared-Error versus Absolute-Error Estimators.
    Statistical Science 12, 4 (1997), 279-300.
    https://doi.org/10.1214/ss/1030037960

