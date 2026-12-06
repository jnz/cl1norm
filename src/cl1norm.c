/**
 * @file cl1norm.c
 *
 * SIMPLEX LINEAR PROGRAMMING SOLVER -- C core
 * ===========================================
 *
 * This function uses a modification of the simplex
 * method of linear programming to calculate an l1 solution
 * to a k-by-n system of linear equations
 *             A*X=B
 * subject to l linear equality constraints
 *             C*X=D
 * and m linear inequality constraints
 *             E*X <= F
 *
 * C/C++ code by Jan Zwiener (2015).
 *
 * This file is the whole solver: plain C99, no dynamic memory, nothing but
 * <math.h> and <stdlib.h>. The algorithm itself lives in cl1norm_impl.inc,
 * which is included twice below to produce cl1_c_double() and cl1_c_float()
 * from one source. The interface is documented in cl1norm.h.
 *
 * The convenience wrappers are separate files on top of this one:
 *   cl1norm_eigen.cpp  C++ interface for the Eigen math library
 *   cl1norm_mex.c      MATLAB mex gateway
 *
 * Based on:
 *     [552] I. Barrodale and F. D. K. Roberts. 1980.
 *           Algorithm 552: Solution of the Constrained l1 Linear
 *           Approximation Problem [F4].
 *           ACM Trans. Math. Softw. 6, 2 (June 1980), 231-235.
 *           https://doi.org/10.1145/355887.355896
 *           -- the algorithm, and the parameter conventions
 *              (K, L, M, N, Q, KODE, TOLER, ITER, X, RES, ERROR, CU, IU, S)
 *              of the low level interface cl1_c_double() / cl1_c_float().
 *
 *     [BR78] I. Barrodale and F. D. K. Roberts. 1978.
 *           An Efficient Algorithm for Discrete l1 Linear Approximation
 *           with Linear Constraints.
 *           SIAM J. Numer. Anal. 15, 3 (June 1978), 603-611.
 *           https://doi.org/10.1137/0715040
 *           -- derives the algorithm. Section 2 and Tables 1-3 explain the
 *              condensed tableau and the two modifications that make the
 *              method fast. The comments in cl1norm_impl.inc refer to it
 *              as [BR78].
 *
 * test/test_differential.cpp compares the solver bit for bit against a frozen
 * reference implementation (test/reference/) on a large randomized corpus,
 * so restructuring the code cannot change its results unnoticed.
 * @{ */

/******************************************************************************
 * INCLUDE FILES
 ******************************************************************************/

#include "cl1norm.h"

#include <limits.h> /* INT_MAX */
#include <math.h>   /* fabs() */
#include <stdint.h> /* SIZE_MAX */
#include <stdlib.h> /* abs(), NULL */

#if defined(CL1_NO_FLOAT) && defined(CL1_NO_DOUBLE)
#error "CL1_NO_FLOAT and CL1_NO_DOUBLE together leave nothing to compile"
#endif

/******************************************************************************
 * ARRAY BOUNDS CHECK
 ******************************************************************************/

/* helper function to make sure the array access is not out of bound */
#ifdef NDEBUG
#define DBGCHECK(row, col, rows_total, cols_total, line) (0)
#else

#ifndef CL1_BOUNDS_ERROR
#include <stdio.h> /* printf(), only for the default bounds check report */
/* test/run_tests.sh greps for this exact message, keep it in sync */
#define CL1_BOUNDS_ERROR(line, row, col) \
    printf("Error in line %i: row %i col %i\n", (line), (row), (col))
#endif

static int DBGCHECK(int row, int col, int rows_total, int cols_total, int line)
{
    row--; col--;
    if (row >= rows_total || col >= cols_total || row < 0 || col < 0)
    {
        CL1_BOUNDS_ERROR(line, row, col);
    }
    return 0; /* always return 0 to be transparent to the MAT() macro */
}
#endif

/* helper macro for MATRIX access. This is using column-major access
 * (as MATLAB and Eigen do).
 * The index is 1-based, like the row and column numbers of the tableau
 * in [BR78].
 * DBGCHECK is here to make sure we don't mess something up.
 * DBGCHECK is only active if NDEBUG is not defined. */
#define MAT(M, row, column, rows_total, cols_total) \
    M[(((row)-1) + ((column)-1)*(rows_total)) + \
    DBGCHECK(row, column, rows_total, cols_total, __LINE__)] /* column-major */

/******************************************************************************
 * SOLVER INSTANCES
 *
 * C has no templates, so the kernel is included once per type. `real`,
 * `acc_real` and CL1_FN() are what cl1norm_impl.inc is written against.
 *
 * acc_real is the type of the two sums the kernel accumulates over all rows
 * of the tableau (the cost row at the start of a phase, and the objective in
 * the solution read-out). With CL1_FLOAT_DOUBLE_ACCUMULATOR the float
 * instance accumulates them in double. That is not the default: on a
 * randomized corpus the results were the same (identical solution in 96% of
 * the problems, the rest equally often better or worse), while on an FPU
 * without double support (Cortex-M4F) the soft-float sums made the float
 * solver 10-36% slower and pulled in some 1.4 KB of libgcc.
 *
 * CL1_CHECK_TOL is the relative tolerance of the result check in
 * cl1_solve_*() (cl1_result_ok() in cl1norm_impl.inc, defaults in
 * cl1norm.h). It was chosen on randomized corpora: the largest deviation
 * seen in correct results was about 3e-6 in double (on badly scaled
 * problems, 1e-13 otherwise) and 1.2e-3 in float, while broken float
 * results deviated by 6e-2 and more.
 * Build with -DCL1_NO_RESULT_CHECK to leave the check out.
 ******************************************************************************/

#ifndef CL1_NO_DOUBLE
#define real double
#define acc_real double
#define CL1_FN(name) name##_double
#define CL1_DEFAULT_TOL CL1_DEFAULT_TOLERANCE
#define CL1_CHECK_TOL CL1_RESULT_CHECK_TOLERANCE
#include "cl1norm_impl.inc"
#undef CL1_CHECK_TOL
#undef CL1_DEFAULT_TOL
#undef CL1_FN
#undef acc_real
#undef real
#endif

#ifndef CL1_NO_FLOAT
#define real float
#ifdef CL1_FLOAT_DOUBLE_ACCUMULATOR
#define acc_real double
#else
#define acc_real float
#endif
#define CL1_FN(name) name##_float
#define CL1_DEFAULT_TOL CL1_DEFAULT_TOLERANCE_FLOAT
#define CL1_CHECK_TOL CL1_RESULT_CHECK_TOLERANCE_FLOAT
#include "cl1norm_impl.inc"
#undef CL1_CHECK_TOL
#undef CL1_DEFAULT_TOL
#undef CL1_FN
#undef acc_real
#undef real
#endif

/* @} */
