CL1NORM: Simplex L1 Solver Function
===================================

[![tests](https://github.com/jnz/cl1norm/actions/workflows/tests.yml/badge.svg)](https://github.com/jnz/cl1norm/actions/workflows/tests.yml)


This module, written in C (with a C++ wrapper and a MATLAB interface), solves
linear programming problems in the following form:

    A*x = b

**A** is a known design matrix, **b** is a known vector (e.g. from measurements).
The vector **x** is the resulting L1 solution calculated by the `cl1norm` function:

    x = cl1norm(A, b);

![gif](doc/cl1example.gif?raw=1)

The sum of the absolute values of the residuals is minimized (L1 norm):

    min. Σ( |b - A*x| )

Optionally linear constraints and linear inequality constraints can be specified:

    C*x = d

and

    E*x <= f

The vector **x** is then calculated by the `cl1norm` function:

    x = cl1norm(A, b, C, d, E, f);

Based on the extremely well done and valuable work of Barrodale
and Roberts:

    I. Barrodale and F. D. K. Roberts. 1980.
    Algorithm 552:
    Solution of the Constrained L1 Linear Approximation Problem [F4].
    ACM Trans. Math. Softw. 6, 2 (June 1980), 231-235.
    https://doi.org/10.1145/355887.355896

The algorithm implemented by that FORTRAN code is derived in:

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

Speed
-----

### Benchmark: PC

cl1norm compared with other L1 solvers: *k* observations, *n* unknowns, every 7th observation
a gross outlier, *l* equality and *m* inequality constraints. Single
threaded on one P-core of an Intel Raptor Lake i5 CPU, median of repeated runs,
times in ms.

Example: `constr 50x5 l2 m10` is k = 50, n = 5, l = 2, m = 10.

| problem (k x n)       | cl1norm | HiGHS simplex | HiGHS IPM |  ECOS | Clarabel | statsmodels |
|-----------------------|--------:|--------------:|----------:|------:|---------:|------------:|
| fit 20x2              |  0.0026 |          0.15 |      0.30 | 0.044 |    0.081 |        0.62 |
| fit 50x5              |  0.0074 |          0.39 |      0.73 |  0.18 |     0.27 |        1.20 |
| fit 100x10            |   0.046 |          1.21 |      2.12 |  0.59 |     0.91 |        2.20 |
| fit 200x10            |    0.13 |          2.93 |      4.10 |  1.26 |     2.00 |        3.28 |
| constr 50x5 l2 m10    |  0.0079 |          0.55 |      0.91 |  0.22 |     0.29 |           – |
| constr 100x10 l3 m20  |   0.061 |          1.58 |      2.50 |  0.80 |     0.98 |           – |
| fit 1000x5            |    0.66 |          27.6 |      16.4 |  5.14 |     6.24 |        3.50 |
| fit 10000x5           |    46.9 |          1985 |       270 |  64.7 |     81.8 |        13.3 |
| fit 1000x20           |    2.72 |          54.5 |      49.6 |  17.7 |     23.8 |        11.3 |
| fit 10000x20          |     108 |          3713 |       896 |   278 |      330 |        29.1 |
| constr 2000x10 l3 m20 |    3.92 |           117 |      61.7 |  18.2 |     22.9 |           – |

* HiGHS 1.16, ECOS 2.0, Clarabel 0.11, statsmodels 0.15.
* For small and medium problems cl1norm is 10 to 30 times faster than the
  fastest general LP solver. Its run time grows almost with k² though, that of
  the interior point methods about linearly with k: at k = 10000 ECOS is
  close (n = 5) and the approximate IRLS of statsmodels is faster from about
  k = 5000 on. This matches the classic result of Portnoy and Koenker that
  the Barrodale-Roberts simplex is hard to beat up to a few thousand
  observations, and interior point methods win for large problems:

      S. Portnoy and R. Koenker. 1997.
      The Gaussian Hare and the Laplacian Tortoise: Computability of
      Squared-Error versus Absolute-Error Estimators.
      Statistical Science 12, 4 (1997), 279-300.
      https://doi.org/10.1214/ss/1030037960

Accuracy, worst case over all problems: the objective `Σ|b - A*x|` relative
to the best solver, and the largest violation of a constraint:

| solver          | objective gap | constraint violation |
|-----------------|--------------:|---------------------:|
| cl1norm         |       2.7e-13 |              1.4e-15 |
| HiGHS simplex   |       2.7e-13 |              7.4e-15 |
| HiGHS IPM       |       2.7e-13 |              7.4e-15 |
| ECOS            |       5.1e-10 |              1.7e-10 |
| Clarabel        |       4.2e-09 |              1.3e-14 |
| statsmodels     |       9.6e-08 |                    – |

The simplex solvers end in a vertex and are exact up to rounding, the interior
point solvers stop at a tolerance.

### Benchmark: Cortex-M4F

The same benchmark on an STM32F429 (Cortex-M4F with single precision FPU, 180
MHz, flash with ART accelerator), arm-none-eabi-gcc 14.3 `-O2`.  `double` is
soft-float on this core, `float` runs on the FPU. ECOS is the only solver of
the PC benchmark that runs on this MCU (but still requires dynamic memory allocation
with `malloc()`).
cl1norm solves all problems in a fixed workspace whose size is known at compile
time, 27 KB for the largest one (200x10, double), 15 KB in float.

| problem (k x n)      | iterations | cl1norm double [ms] | cl1norm float [ms] | ECOS double [ms] |
|----------------------|-----------:|--------------------:|-------------------:|-----------------:|
| fit 20x2             |          4 |                 1.0 |               0.12 |               83 |
| fit 50x5             |         12 |                10.0 |               0.95 |              371 |
| fit 100x5            |         16 |                27.8 |               2.70 |    out of memory |
| fit 100x10           |         31 |                65.4 |               5.84 |    out of memory |
| fit 200x10           |         44 |                 187 |               17.0 |    out of memory |
| constr 50x5 l2 m10   |         10 |                9.14 |               0.91 |              442 |
| constr 100x10 l3 m20 |         34 |                83.3 |               7.72 |    out of memory |

* RAM: cl1norm needs only the workspace of `CL1_WORK_LEN`/`CL1_IWORK_LEN`,
  e.g. 1.5 KB (double) or 0.9 KB (float) for 20x2, and no heap.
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


MATLAB
------

### Re-build the MATLAB mex file

Pre-compiled MATLAB `.mex` binaries for Windows and Linux are available in the
build/ folder.

To re-build from source, type in the MATLAB console (in the repository root):

    mex -O -output cl1norm src/cl1norm_mex.c src/cl1norm.c

The sources are C99. Older MATLAB releases on Linux pass `-ansi` to gcc; if the
build complains, add `CFLAGS='$CFLAGS -std=c99'` to the `mex` command.

![gif](doc/mexcompile.gif?raw=1)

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

C++ environment
---------------

The function can be used in a C++ program with the Eigen math library
(link: https://eigen.tuxfamily.org/). Include `cl1norm_eigen.h` and add
`cl1norm.c` and `cl1norm_eigen.cpp` to the build. Only the `Eigen/Core`
module is required, `cl1norm_eigen.h` does not pull in any decomposition
module.

For `Eigen::Matrix<double>` the following function can be used:

    int cl1_double(const Matrix<double, Dynamic, Dynamic>& A,
                   const Matrix<double, Dynamic, 1>& B,
                   Matrix<double, Dynamic, 1>& X,
                   const Matrix<double, Dynamic, Dynamic>* C,
                   const Matrix<double, Dynamic, 1>* D,
                   const Matrix<double, Dynamic, Dynamic>* E,
                   const Matrix<double, Dynamic, 1>* F,
                   ... )

and for `Eigen::Matrix<float>`:

    int cl1_float(const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>& A,
                  const Eigen::Matrix<float, Eigen::Dynamic, 1>& B,
                  Eigen::Matrix<float, Eigen::Dynamic, 1>& X,
                  const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>* C,
                  const Eigen::Matrix<float, Eigen::Dynamic, 1>* D,
                  const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>* E,
                  const Eigen::Matrix<float, Eigen::Dynamic, 1>* F,
                  ... )

Note: optional input arguments (C,D,E,F) are handed over as pointers and can be set to NULL.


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

Compile time options for `cl1norm.c`:

* `CL1_NO_FLOAT` / `CL1_NO_DOUBLE`: leave out the variant not needed
  (saves flash on embedded targets).
* `NDEBUG`: removes the internal array bounds check. Recommended for
  production builds.
* `CL1_BOUNDS_ERROR(line, row, col)`: called when the bounds check trips.
  Defaults to `printf()`, can be re-routed.
* `CL1_FLOAT_DOUBLE_ACCUMULATOR`: the float solver sums in `double` internally,
  as the original Algorithm 552. Off by default: no measurable gain in
  accuracy, but slower on FPUs without double support (Cortex-M4F: 10-36 %).

### Low level interface

`cl1_c_double()` / `cl1_c_float()` are Algorithm 552 as published.

    void cl1_c_double(int k, int l, int m, int n,
                      int klmd, int klm2d, int nklmd, int n2d, double *q,
                      int *kode, double toler, int *iter, double *x,
                      double *res, double *error, double *cu, int *iu, int *s);

    void cl1_c_float(...); /* same, with float */

The caller provides every array, the workspace included. The parameters are
those of the published Algorithm 552 and are documented in `cl1norm.h`.

In the originally published FORTRAN code the **A**, **b**, **C**, **d**, **E**
and **f** matrices are collected in a single column-major **q** matrix with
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

