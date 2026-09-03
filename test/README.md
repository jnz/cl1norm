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
    make sanitize     # run under ASan/UBSan (Linux/macOS, see below)
    make update-eigen # refresh the vendored Eigen subset (needs network)
    make clean

`make` exits with a non zero status if a test fails, so it can be dropped
into CI as is -- `.github/workflows/tests.yml` does exactly that and runs the
suite on Linux (gcc and clang), macOS and Windows/MinGW, plus an ASan/UBSan
job and a coverage job that fails below 90% line / 80% branch coverage. A single test (or a group) can be selected by name:

    ./build/cl1norm_test c_kode1      # runs every test whose name contains this

Layout
------

| file                      | content                                           |
|---------------------------|---------------------------------------------------|
| `test_framework.h`        | `TEST()` registration and `CHECK_*` macros        |
| `test_main.cpp`           | framework implementation and `main()`             |
| `cl1_typed.h`             | `TEST_TYPED()`: runs a scenario for float+double  |
| `l1_reference.h`          | independent brute force L1 solver, seeded RNG     |
| `run_tests.sh`            | runs the binary, turns silent failures into errors|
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

Using it as a regression suite
------------------------------

The suite is built to survive a restructuring of `cl1norm.cpp` without
needing to be rewritten:

* **Results are checked against an independent oracle, not against golden
  values** taken from the current implementation. A refactoring is free to
  pivot in a different order and return a different (equally optimal) vertex.
* **Where an L1 optimum is not unique, only the objective is asserted**, never
  the individual `x` values. Specific `x` values are pinned only where the
  problem has a provably unique solution (square regular systems, a median,
  an interpolating fit).
* **No test asserts an iteration count** or any other internal bookkeeping.
* `run_tests.sh` fails the build if `DBGCHECK()` reports an out of bounds
  matrix access. Outside of MATLAB that check can only *print* and then
  performs the access anyway, so without this the suite would report success
  while stepping outside the `q` matrix — the most likely consequence of
  reworking the 1-based `MAT()` index arithmetic.
* `make sanitize` adds ASan/UBSan on top. It needs `libasan`/`libubsan`, so
  it works with GCC or clang on Linux and macOS; the MinGW toolchain on
  Windows does not ship those runtimes.

This was measured, not assumed: ten plausible refactoring slips were injected
into `cl1norm.cpp` (off-by-one loop bounds, flipped comparison operators, a
lost sign, a changed tie-break) and the suite was run against each. Every
mutant that changes observable behaviour is caught. The ones that survive are
equivalent mutants — for example negating a row whose right hand side is zero
does not change `|0 - a*x| = |0 + a*x|`, and the label values tested with
`ii > 0` are initialised to `1..n` and `n+i`, so they are never zero.

What the suite does **not** protect against, and what to keep in mind when
changing the solver kernel:

* the paths listed under *Coverage* below are not exercised at all
* the MATLAB `mexFunction()` entry point is not compiled here, so argument
  parsing, the `nargin`/`nargout` handling and the MATLAB error messages are
  untested — check those in MATLAB after touching the mex layer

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
