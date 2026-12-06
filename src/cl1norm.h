#ifndef CL1NORM_H
#define CL1NORM_H

/*
 * CL1NORM -- constrained L1 solver, C interface.
 * ==============================================
 *
 * Pure C99, no dependencies beyond <math.h> and <stdlib.h>, no dynamic
 * memory: the caller hands in every array, workspace included. To use it,
 * add cl1norm.c to the build (it includes cl1norm_impl.inc, keep the two
 * side by side) and include this header.
 *
 * Two interfaces:
 *
 *   cl1_solve_double() / cl1_solve_float()
 *       A, b, C, d, E, f as separate matrices (column- or row-major) and a
 *       workspace sized by CL1_WORK_LEN() / CL1_IWORK_LEN(). Start here.
 *
 *   cl1_c_double() / cl1_c_float()
 *       the low level interface in the conventions of Algorithm 552: one
 *       packed Q tableau that is destroyed, KODE=1 sign restrictions, all
 *       dimensions explicit.
 *
 * Compile time options for cl1norm.c:
 *
 *   CL1_NO_FLOAT    leave out cl1_c_float()   (saves flash if only double
 *   CL1_NO_DOUBLE   leave out cl1_c_double()   or only float is needed)
 *   NDEBUG          removes the internal array bounds check (recommended
 *                   for production builds, the check is slow)
 *   CL1_BOUNDS_ERROR(line, row, col)
 *                   called by the bounds check when it trips, defaults to a
 *                   printf(). Define it to hook in your own assert/logging.
 *   CL1_FLOAT_DOUBLE_ACCUMULATOR
 *                   the float solver accumulates its two sums over all
 *                   tableau rows in double. Off by default: it
 *                   made no measurable difference in accuracy, but costs
 *                   speed and flash on FPUs without double support.
 *
 * C++ users with Eigen: cl1norm_eigen.h offers a matrix based interface.
 */

/* The parameter names and semantics follow Algorithm 552 (references in
   cl1norm.c). Only the parameters that are actually written back are
   pointers, so the signature itself says what is in and what is out:

     in     K, L, M, N, KLMD, KLM2D, NKLMD, N2D, TOLER
     in/out KODE, ITER, Q, X, RES   (X and RES are inputs only when KODE=1)
     out    ERROR
     work   CU, IU, S

   THIS FUNCTION USES A MODIFICATION OF THE SIMPLEX
   METHOD OF LINEAR PROGRAMMING TO CALCULATE AN L1 SOLUTION
   TO A K BY N SYSTEM OF LINEAR EQUATIONS
               AX=B
   SUBJECT TO L LINEAR EQUALITY CONSTRAINTS
               CX=D
   AND M LINEAR INEQUALITY CONSTRAINTS
               EX.LE.F.
   DESCRIPTION OF PARAMETERS
   K      NUMBER OF ROWS OF THE MATRIX A (K.GE.1).
   L      NUMBER OF ROWS OF THE MATRIX C (L.GE.0).
   M      NUMBER OF ROWS OF THE MATRIX E (M.GE.0).
   N      NUMBER OF COLUMNS OF THE MATRICES A,C,E (N.GE.1).
   KLMD   SET TO AT LEAST K+L+M FOR ADJUSTABLE DIMENSIONS.
   KLM2D  SET TO AT LEAST K+L+M+2 FOR ADJUSTABLE DIMENSIONS.
   NKLMD  SET TO AT LEAST N+K+L+M FOR ADJUSTABLE DIMENSIONS.
   N2D    SET TO AT LEAST N+2 FOR ADJUSTABLE DIMENSIONS
   Q      TWO DIMENSIONAL REAL ARRAY WITH KLM2D ROWS AND
          AT LEAST N2D COLUMNS.
          ON ENTRY THE MATRICES A,C AND E, AND THE VECTORS
          B,D AND F MUST BE STORED IN THE FIRST K+L+M ROWS
          AND N+1 COLUMNS OF Q AS FOLLOWS
               A B
           Q = C D
               E F
          THESE VALUES ARE DESTROYED BY THE SUBROUTINE.
   KODE   A CODE USED ON ENTRY TO, AND EXIT
          FROM, THE SUBROUTINE.
          ON ENTRY, THIS SHOULD NORMALLY BE SET TO 0.
          HOWEVER, IF CERTAIN NONNEGATIVITY CONSTRAINTS
          ARE TO BE INCLUDED IMPLICITLY, RATHER THAN
          EXPLICITLY IN THE CONSTRAINTS EX.LE.F, THEN KODE
          SHOULD BE SET TO 1, AND THE NONNEGATIVITY
          CONSTRAINTS INCLUDED IN THE ARRAYS X AND
          RES (SEE BELOW).
          ON EXIT, KODE HAS ONE OF THE
          FOLLOWING VALUES
               0- OPTIMAL SOLUTION FOUND,
               1- NO FEASIBLE SOLUTION TO THE
                  CONSTRAINTS,
               2- CALCULATIONS TERMINATED
                  PREMATURELY DUE TO ROUNDING ERRORS,
               3- MAXIMUM NUMBER OF ITERATIONS REACHED.
   TOLER  A SMALL POSITIVE TOLERANCE. EMPIRICAL
          EVIDENCE SUGGESTS TOLER = 10**(-D*2/3),
          WHERE D REPRESENTS THE NUMBER OF DECIMAL
          DIGITS OF ACCURACY AVAILABLE. ESSENTIALLY,
          THE SUBROUTINE CANNOT DISTINGUISH BETWEEN ZERO
          AND ANY QUANTITY WHOSE MAGNITUDE DOES NOT EXCEED
          TOLER. IN PARTICULAR, IT WILL NOT PIVOT ON ANY
          NUMBER WHOSE MAGNITUDE DOES NOT EXCEED TOLER.
   ITER   ON ENTRY ITER MUST CONTAIN AN UPPER BOUND ON
          THE MAXIMUM NUMBER OF ITERATIONS ALLOWED.
          A SUGGESTED VALUE IS 10*(K+L+M). ON EXIT ITER
          GIVES THE NUMBER OF SIMPLEX ITERATIONS.
   X      ONE DIMENSIONAL REAL ARRAY OF SIZE AT LEAST N2D.
          ON EXIT THIS ARRAY CONTAINS A
          SOLUTION TO THE L1 PROBLEM. IF KODE=1
          ON ENTRY, THIS ARRAY IS ALSO USED TO INCLUDE
          SIMPLE NONNEGATIVITY CONSTRAINTS ON THE
          VARIABLES. THE VALUES -1, 0, OR 1
          FOR X(J) INDICATE THAT THE J-TH VARIABLE
          IS RESTRICTED TO BE .LE.0, UNRESTRICTED,
          OR .GE.0 RESPECTIVELY.
   RES    ONE DIMENSIONAL REAL ARRAY OF SIZE AT LEAST KLMD.
          ON EXIT THIS CONTAINS THE RESIDUALS B-AX
          IN THE FIRST K COMPONENTS, D-CX IN THE
          NEXT L COMPONENTS (THESE WILL BE =0),AND
          F-EX IN THE NEXT M COMPONENTS. IF KODE=1 ON
          ENTRY, THIS ARRAY IS ALSO USED TO INCLUDE SIMPLE
          NONNEGATIVITY CONSTRAINTS ON THE RESIDUALS
          B-AX. THE VALUES -1, 0, OR 1 FOR RES(I)
          INDICATE THAT THE I-TH RESIDUAL (1.LE.I.LE.K) IS
          RESTRICTED TO BE .LE.0, UNRESTRICTED, OR .GE.0
          RESPECTIVELY.
   ERROR  ON EXIT, THIS GIVES THE MINIMUM SUM OF
          ABSOLUTE VALUES OF THE RESIDUALS.
   CU     A TWO DIMENSIONAL REAL ARRAY WITH TWO ROWS AND
          AT LEAST NKLMD COLUMNS USED FOR WORKSPACE.
   IU     A TWO DIMENSIONAL INTEGER ARRAY WITH TWO ROWS AND
          AT LEAST NKLMD COLUMNS USED FOR WORKSPACE.
   S      INTEGER ARRAY OF SIZE AT LEAST KLMD, USED FOR
          WORKSPACE.
*/

#include <stddef.h> /* size_t */

#ifdef __cplusplus
extern "C" {
#endif

/* Return codes, i.e. the values of KODE on exit. */
typedef enum cl1_result_enum
{
    CL1_OPT_SOL_FOUND      = 0, /* optimal solution found */
    CL1_NO_SOL_FOUND       = 1, /* no feasible solution to the constraints */
    CL1_ROUNDING_ERRORS    = 2, /* calculations terminated prematurely due to rounding errors */
    CL1_MAX_ITER           = 3, /* maximum number of iterations reached */
    CL1_MATRIX_DIM_INVALID = 4, /* invalid input dimensions (convenience interfaces only) */
    CL1_WORKSPACE_TOO_SMALL = 5, /* work/iwork missing or shorter than CL1_WORK_LEN/CL1_IWORK_LEN */
    CL1_INVALID_ARGUMENT   = 6, /* a required pointer is NULL or the layout is unknown */

    CL1_RESULT_MAX
} cl1_result_t;

/* Memory layout of the matrices handed to cl1_solve_*(). */
typedef enum cl1_layout_enum
{
    CL1_COL_MAJOR = 0, /* A(i,j) = A[i + j*rows]  (FORTRAN, MATLAB, Eigen) */
    CL1_ROW_MAJOR = 1  /* A(i,j) = A[i*cols + j]  (C arrays: double A[K][N]) */
} cl1_layout_t;

/* ------------------------------------------------------------------------
 * Convenience interface
 * ------------------------------------------------------------------------
 *
 * Solves  min sum(|b - A*x|)  subject to  C*x = d  and  E*x <= f.
 *
 *   k, l, m, n   rows of A, rows of C, rows of E, number of unknowns.
 *                k >= 1, n >= 1, l >= 0, m >= 0.
 *   A, b         k x n matrix and k vector (required).
 *   C, d         l x n matrix and l vector (ignored and may be NULL if l == 0).
 *   E, f         m x n matrix and m vector (ignored and may be NULL if m == 0).
 *                f_i = +Inf means no upper bound: that row is left out
 *                (its residual is +Inf).
 *   layout       memory layout of A, C and E: CL1_COL_MAJOR or CL1_ROW_MAJOR.
 *                The inputs are never modified, they are copied into the
 *                workspace (the solver works in place on its tableau).
 *   tolerance    see TOLER below; <= 0 selects CL1_DEFAULT_TOLERANCE (double)
 *                or CL1_DEFAULT_TOLERANCE_FLOAT (float).
 *   max_iter     iteration limit; <= 0 selects 10*(k+l+m).
 *   x            out: the solution, n values (required).
 *   res          out: [b - A*x ; d - C*x ; f - E*x], k+l+m values (or NULL).
 *   error        out: the minimum sum of |b - A*x| (or NULL).
 *   iterations   out: the number of simplex iterations (or NULL).
 *   work         workspace of at least CL1_WORK_LEN(k, l, m, n) reals.
 *   iwork        workspace of at least CL1_IWORK_LEN(k, l, m, n) ints.
 *
 * The workspace size macros are compile time constants for constant
 * arguments, so the workspace can be allocated statically:
 *
 *     static double work[CL1_WORK_LEN(K, L, M, N)];
 *     static int   iwork[CL1_IWORK_LEN(K, L, M, N)];
 *
 * Returns CL1_OPT_SOL_FOUND, CL1_NO_SOL_FOUND, CL1_ROUNDING_ERRORS or
 * CL1_MAX_ITER from the solver (x, res, error and iterations are written in
 * all four cases), or CL1_MATRIX_DIM_INVALID, CL1_WORKSPACE_TOO_SMALL or
 * CL1_INVALID_ARGUMENT before solving (then no output is written).
 *
 * Result check: an optimal result is checked against the original data,
 * because rounding errors that build up in the tableau (mostly in float) can
 * otherwise end in a wrong x that is still reported as optimal. The
 * residuals are recomputed from A, b, C, d, E, f and must agree with res and
 * error, and the constraints must hold, each within a relative tolerance of
 * CL1_RESULT_CHECK_TOLERANCE (double, 1e-5) or
 * CL1_RESULT_CHECK_TOLERANCE_FLOAT (float, 1e-2) of the row's magnitude.
 * If not, CL1_ROUNDING_ERRORS is returned instead of CL1_OPT_SOL_FOUND; x,
 * res and error are written as they are. The check costs about one simplex
 * iteration. Both tolerances can be set at compile time, and
 * -DCL1_NO_RESULT_CHECK removes the check. The low level cl1_c_*() does not
 * check its result.
 *
 * NaN or Inf in the data (other than +Inf in f) never comes back as an
 * optimal solution: the solver ends with CL1_NO_SOL_FOUND or
 * CL1_ROUNDING_ERRORS, or the result check catches it.
 *
 * For the KODE=1 sign restrictions use the low level cl1_c_*() below.
 */

#define CL1_WORK_LEN(k, l, m, n)                                              \
    ((size_t)((k) + (l) + (m) + 2) * (size_t)((n) + 2)   /* Q tableau   */   \
     + (size_t)((n) + 2)                                  /* X           */   \
     + (size_t)((k) + (l) + (m))                          /* RES         */   \
     + (size_t)2 * (size_t)((n) + (k) + (l) + (m) + 2))   /* CU          */

#define CL1_IWORK_LEN(k, l, m, n)                                             \
    ((size_t)2 * (size_t)((n) + (k) + (l) + (m) + 2)      /* IU          */   \
     + (size_t)((k) + (l) + (m)))                          /* S           */

#ifndef CL1_NO_DOUBLE
cl1_result_t cl1_solve_double(int k, int l, int m, int n,
                              const double *A, const double *b,
                              const double *C, const double *d,
                              const double *E, const double *f,
                              cl1_layout_t layout,
                              double tolerance, int max_iter,
                              double *x, double *res,
                              double *error, int *iterations,
                              double *work, size_t work_len,
                              int *iwork, size_t iwork_len);
#endif

#ifndef CL1_NO_FLOAT
cl1_result_t cl1_solve_float(int k, int l, int m, int n,
                             const float *A, const float *b,
                             const float *C, const float *d,
                             const float *E, const float *f,
                             cl1_layout_t layout,
                             float tolerance, int max_iter,
                             float *x, float *res,
                             float *error, int *iterations,
                             float *work, size_t work_len,
                             int *iwork, size_t iwork_len);
#endif

/* ------------------------------------------------------------------------
 * Low level interface: the packed tableau in the conventions of Algorithm
 * 552 (see the description of the parameters at the top of this file).
 * ------------------------------------------------------------------------ */

/* Default TOLER used by the convenience wrappers (Eigen, MATLAB) when the
   caller does not supply one. If you change CL1_DEFAULT_TOLERANCE, update
   the MATLAB help text in cl1norm_mex.c as well. */
#define CL1_DEFAULT_TOLERANCE       (2e-11)
#define CL1_DEFAULT_TOLERANCE_FLOAT (1e-5)

/* Relative tolerance of the result check in cl1_solve_*() (see there).
   Defining them when compiling cl1norm.c overrides the defaults. */
#ifndef CL1_RESULT_CHECK_TOLERANCE
#define CL1_RESULT_CHECK_TOLERANCE       (1e-5)
#endif
#ifndef CL1_RESULT_CHECK_TOLERANCE_FLOAT
#define CL1_RESULT_CHECK_TOLERANCE_FLOAT (1e-2)
#endif

#ifndef CL1_NO_DOUBLE
void cl1_c_double(int k, int l, int m, int n,
                  int klmd, int klm2d, int nklmd, int n2d, double *q,
                  int *kode, double toler, int *iter, double *x,
                  double *res, double *error, double *cu, int *iu, int *s);
#endif

#ifndef CL1_NO_FLOAT
/* Be aware that the float (32-bit) version ideally needs a well
   conditioned A matrix. If in doubt, use the double version. */
void cl1_c_float(int k, int l, int m, int n,
                 int klmd, int klm2d, int nklmd, int n2d, float *q,
                 int *kode, float toler, int *iter, float *x,
                 float *res, float *error, float *cu, int *iu, int *s);
#endif

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* CL1NORM_H */
