cl1norm test suite
==================

Unit tests for `src/cl1norm.cpp` with an optional gcov/gcovr code coverage
report.

Requirements
------------

* a C++ compiler (`g++`, tested with MinGW-w64 GCC 14 and GCC on Linux)
* GNU make and a POSIX shell (on Windows: Git Bash or MSYS2)
* for the coverage report: `gcov` (ships with GCC) and
  [`gcovr`](https://gcovr.com/) (`pip install gcovr`)

That is all — **no network access and no Eigen installation are needed.** A
trimmed Eigen 3.4.0 header subset is vendored in `test/third_party/eigen`
(see `test/third_party/README.md` for what it contains and how to refresh
it). To build against your own copy instead:

    make EIGEN_DIR=/usr/include/eigen3

Running
-------

    cd test
    make              # build and run all tests
    make coverage     # build instrumented, run, write coverage/
    make update-eigen # refresh the vendored Eigen subset (needs network)
    make clean

`make` exits with a non zero status if a test fails, so it can be dropped
into CI as is. A single test (or a group) can be selected by name:

    ./build/cl1norm_test c_kode1      # runs every test whose name contains this

Layout
------

| file                      | content                                           |
|---------------------------|---------------------------------------------------|
| `test_framework.h`        | `TEST()` registration and `CHECK_*` macros        |
| `test_main.cpp`           | framework implementation and `main()`             |
| `cl1_typed.h`             | `TEST_TYPED()`: runs a scenario for float+double  |
| `l1_reference.h`          | independent brute force L1 solver, seeded RNG     |
| `third_party/eigen/`      | vendored Eigen subset (see its README)            |
| `test_c_interface.cpp`    | tests for `cl1_c_double()` / `cl1_c_float()`      |
| `test_eigen_interface.cpp`| tests for `cl1_double()` / `cl1_float()`          |

What is tested
--------------

* exact, overdetermined and underdetermined systems, in float and double
* the defining property of the L1 norm (median behaviour, robustness against
  gross outliers, where a least squares fit fails)
* equality constraints `C*x = D`, inequality constraints `E*x <= F` and both
  at the same time, including redundant and fully determining constraint sets
* the `kode = 1` sign restrictions on the unknowns and on the residuals
* the residual vector layout `[B - A*x ; D - C*x ; F - E*x]`
* all return codes that can be provoked from the outside:
  `CL1_OPT_SOL_FOUND`, `CL1_NO_SOL_FOUND` (contradictory constraints),
  `CL1_MAX_ITER` (iteration budget exhausted) and `CL1_MATRIX_DIM_INVALID`
  (every dimension check of the Eigen wrapper)
* default vs. explicitly supplied tolerance and iteration limit
* that repeated calls do not influence each other

How the results are verified
----------------------------

Small problems are cross checked against `l1_reference()` in
`l1_reference.h`, a brute force solver that enumerates every intersection of
`n` of the problem hyperplanes, discards the infeasible ones and returns the
smallest objective. It is exponential and useless in production, but it is
completely independent of the simplex implementation under test.

Larger problems (up to 40x5) are verified structurally instead: the solution
must be feasible, it must interpolate at least `n` observations, and no small
feasible perturbation may decrease the objective — which for a convex problem
is equivalent to global optimality.

All randomized tests use the seeded xorshift generator in `l1_reference.h`,
so a failure is always reproducible.

Coverage
--------

`make coverage` writes into `coverage/`:

* `coverage.txt` — line coverage summary
* `coverage-branches.txt` — branch coverage summary
* `index.html` — annotated source, line by line
* `coverage.xml` — Cobertura XML for CI

Only `src/cl1norm.cpp` is reported; the test code and Eigen are filtered out.
The MATLAB mex entry points (`mexFunction()`, `copymatrix()`) sit behind
`#ifdef MATLAB_MEX_FILE` and are not compiled at all outside of MATLAB, so
they do not appear in the report.

Current status: **~96% line / ~85% branch coverage**. What is left are paths
inside the simplex kernel that cannot be reached through the public interface
with well posed input:

* the `DBGCHECK()` bounds violation message — an internal assertion
* `kode = 2` ("terminated prematurely due to rounding errors"), which needs a
  tableau that has degenerated numerically
* two degenerate pivot paths in the phase 1 handling of artificial variables
  (the `L300` row swap and the `L520` reset)
