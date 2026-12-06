cl1norm test suite
==================

Unit tests for the cl1norm solver (`src/cl1norm.c`) and its Eigen wrapper
(`src/cl1norm_eigen.cpp`) with an optional gcov/gcovr code coverage report.

Requirements
------------

* a C and a C++ compiler (`gcc`/`g++` or `clang`/`clang++`, tested with
  MinGW-w64 GCC 14, GCC and clang on Linux, clang on macOS). The C compiler
  follows `CXX` unless `CC` is set explicitly.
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
    make              # build and run all tests (twice, see below)
    make test-dacc    # only the run with -DCL1_FLOAT_DOUBLE_ACCUMULATOR (part of make)
    make coverage     # build instrumented, run, write coverage/
    make ccheck       # strict C99 build of the core + pure C smoke test (part of make)
    make mexcheck     # type check the MATLAB mex glue (runs as part of make)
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
| `test_differential.cpp`   | bit exact comparison against the frozen original  |
| `reference/`              | frozen pre-refactoring cl1(), the diff oracle     |
| `run_tests.sh`            | runs the binary, turns silent failures into errors|
| `mexstub/mex.h`           | stub MEX API, lets the mex glue be type checked   |
| `mex/build_cl1norm.m`     | builds the mex module (MATLAB)                    |
| `mex/test_cl1norm_mex.m`  | smoke test of the built mex module (MATLAB)       |
| `mex/test_cl1norm_linf.m` | test of `src/cl1norm_linf.m` (MATLAB)             |
| `c_smoke.c`               | pure C build check: C compiler only, no heap      |
| `third_party/eigen/`      | vendored Eigen subset (see its README)            |
| `test_c_interface.cpp`    | tests for `cl1_c_double()` / `cl1_c_float()`      |
| `test_solve_interface.cpp`| tests for `cl1_solve_double()` / `cl1_solve_float()` |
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
* `cl1_solve_*()`: bit identical to `cl1_c_*()` on the hand packed tableau
  (randomized corpus), row-major bit identical to column-major, const inputs,
  optional outputs, defaults, workspace bounds and every argument check
* the result check of `cl1_solve_*()`, on a badly scaled randomized corpus:
  it never changes an output and turns only `CL1_OPT_SOL_FOUND` into
  `CL1_ROUNDING_ERRORS`; an accepted result satisfies the data within the
  check tolerance, a flagged one clearly does not (recomputed independently
  in double), broken float results are caught, and NaN is not accepted

The differential test
---------------------

`reference/cl1_reference_impl.cpp` is a mechanically extracted, frozen copy of
the f2c translated `cl1()` as it was before the solver was restructured. It is
compiled into the test binary and not modified, with one exception: the type
of its accumulator, a hard coded `double` in the original, is a template
parameter that defaults to `double`. The original entry points compile to
the same code as before; `cl1_reference_float_float_acc()` is the oracle for
the float solver, which accumulates in float unless the core is built with
`CL1_FLOAT_DOUBLE_ACCUMULATOR`.

`make` therefore runs the suite twice: once with the default core, once with
core and tests built with `-DCL1_FLOAT_DOUBLE_ACCUMULATOR`
(`build/dacc/`, only its summary line is printed). The differential test
picks the oracle that matches, so both float variants are compared bit for
bit.

`test_differential.cpp` runs both implementations over a large randomized
corpus -- rank deficient and duplicated rows, zero rows, exact ties in the
ratio test, values around the tolerance, infeasible constraints, `kode = 1`
sign restrictions, budgets too small to converge -- and requires the results
to be **bit identical**: the return code, the iteration count, the error, the
solution, the residuals, and the complete `q`/`cu`/`iu`/`s` scratch state. A
divergence shows up in the tableau long before it reaches the solution, so
comparing the workspace localises a regression to the iteration that caused
it.

This is what makes a restructuring of the solver kernel checkable at all.
Every executable line of the refactored `cl1()` is reached by that corpus, so
the equivalence evidence covers the whole function rather than a sample of it.
The committed corpus is 80000 problems (about two seconds); it was run at
1000000 during the restructuring itself.

If you deliberately change the numerics, the differential test is *supposed*
to fail -- re-freeze the oracle only after the change is reviewed and
intended.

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

The suite is built to survive a restructuring of the solver without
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
into the solver (off-by-one loop bounds, flipped comparison operators, a
lost sign, a changed tie-break) and the suite was run against each. Every
mutant that changes observable behaviour is caught. The ones that survive are
equivalent mutants — for example negating a row whose right hand side is zero
does not change `|0 - a*x| = |0 + a*x|`, and the label values tested with
`ii > 0` are initialised to `1..n` and `n+i`, so they are never zero.

What the suite does **not** protect against, and what to keep in mind when
changing the solver kernel:

* the MATLAB `mexFunction()` entry point is only *compiled* here, never run
  (see `make mexcheck`). The separate CI workflow `.github/workflows/mex.yml`
  builds it in MATLAB on Linux, Windows and macOS and runs
  `mex/test_cl1norm_mex.m` (argument checks, defaults, outputs) and
  `mex/test_cl1norm_linf.m` (the Chebyshev helper `src/cl1norm_linf.m`);
  locally:

      addpath('test/mex'); build_cl1norm('mex-out'); addpath('mex-out'); test_cl1norm_mex; test_cl1norm_linf

Coverage
--------

`make coverage` writes into `coverage/`:

* `coverage.txt` — line coverage summary
* `coverage-branches.txt` — branch coverage summary
* `index.html` — annotated source, line by line
* `coverage.xml` — Cobertura XML for CI

Only the library is reported (`src/cl1norm.c`, the kernel in
`src/cl1norm_impl.inc` and `src/cl1norm_eigen.cpp`); the test code and Eigen
are filtered out. The MATLAB gateway `src/cl1norm_mex.c` is not part of this
build, so it does not appear in the report. `make mexcheck` at least type
checks it.

Current status: **99.8% line / 87.6% branch coverage**. The single uncovered
line is the `printf()` inside `DBGCHECK()`, an internal assertion that only
fires on a bug. The randomized corpus of the differential test reaches every
other path, including `kode = 2` ("terminated prematurely due to rounding
errors") and the degenerate artificial variable handling in phase 1, which
the hand written tests alone could not provoke.
