/**
 * @file cl1norm.cpp
 *
 * SIMPLEX LINEAR PROGRAMMING SOLVER
 * =================================
 *
 * MEX Arguments: A, B, C, D, E, F
 *  A*X = B
 *  C*X = D
 *  E*X <= F
 *
 * Return value:
 *  X
 *  RESIDUALS (optional)
 *  INFO (optional)
 *
 * @brief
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
 * INFO vector:
 * INFO(1) = return code:
 *                        0- optimal solution found,
 *                        1- no feasible solution to the
 *                           constraints,
 *                        2- calculations terminated
 *                           prematurely due to rounding errors,
 *                        3- maximum number of iterations reached.
 *
 * INFO(2) = minimum sum of absolute values of the residuals.
 * INFO(3) = number of simplex iterations.
 *
 * Based on:
 *     [552] I. Barrodale and F. D. K. Roberts. 1980.
 *           Algorithm 552: Solution of the Constrained l1 Linear
 *           Approximation Problem [F4].
 *           ACM Trans. Math. Softw. 6, 2 (June 1980), 231-235.
 *           https://doi.org/10.1145/355887.355896
 *           -- the published FORTRAN code and the parameter semantics
 *              (K, L, M, N, Q, KODE, TOLER, ITER, X, RES, ERROR, CU, IU, S)
 *              that this file still implements one to one.
 *
 *     [BR78] I. Barrodale and F. D. K. Roberts. 1978.
 *           An Efficient Algorithm for Discrete l1 Linear Approximation
 *           with Linear Constraints.
 *           SIAM J. Numer. Anal. 15, 3 (June 1978), 603-611.
 *           https://doi.org/10.1137/0715040
 *           -- derives the algorithm. Section 2 and Tables 1-3 explain the
 *              condensed tableau and the two modifications that make the
 *              method fast. The comments below refer to it as [BR78].
 *
 *     FORTRAN code:
 *     552.f -- translated by f2c (version 20100827).
 *
 * The f2c output has since been restructured by hand: the GOTO web was turned
 * into ordinary loops, the generated identifiers were given names taken from
 * the papers, and the tableau layout is documented below. This is a pure
 * readability change -- test/test_differential.cpp compares the current code
 * against a frozen copy of the f2c translation and requires bit identical
 * results on a large randomized corpus.
 *
 * Compile in MATLAB as .mex file with:
 *      mex -O cl1norm.cpp
 * @{ */

/******************************************************************************
 * INCLUDE FILES
 ******************************************************************************/

#include <stdio.h> /* printf() in DBGCHECK(), needed in both builds */

#ifdef MATLAB_MEX_FILE
#include "mex.h"
#else
#include <stdbool.h> /* bool type */
#include "cl1norm.h" /* Eigen interface header */
#endif

#include <math.h> /* fabs() */
#include <stdlib.h> /* abs() */

/******************************************************************************
 * DEFINES
 ******************************************************************************/

#define ENABLE_EIGEN_CPP_INTERFACE
#define DEFAULT_TOLERANCE (2e-11) /* change the MATLAB mexFunction() help text
                                    if you change this */

#define DEFAULT_TOLERANCE_FLOAT (1e-5)

/******************************************************************************
 * TYPEDEFS
 ******************************************************************************/

/* some typedefs used in the cl1() function */
#ifdef MATLAB_MEX_FILE
typedef double real;
#else
using namespace Eigen;
#endif

/******************************************************************************
 * LOCAL FUNCTION PROTOTYPES
 ******************************************************************************/

/******************************************************************************
 * FUNCTION BODIES
 ******************************************************************************/

/* helper function to make sure the array access is not out of bound */
#ifdef NDEBUG
#define DBGCHECK(row, col, rows_total, cols_total, line) (0)
#else
static int DBGCHECK(int row, int col, int rows_total, int cols_total, int line)
{
    row--; col--;
    if (row >= rows_total || col >= cols_total || row < 0 || col < 0)
    {
        printf("Error in line %i: row %i col %i\n", line, row, col);
#ifdef MATLAB_MEX_FILE
        mexErrMsgIdAndTxt("JanZwiener:cl1norm:dimension",
                          "cl1norm internal error.");
#endif
    }
    return 0; /* always return 0 to be transparent to the MAT() macro */
}
#endif

/* helper macro for MATRIX access. This is using column-major access
 * for the MEX interface (MATLAB has Fortran roots).
 * The index is not zero-based! So it can be directly used in the
 * Fortran code.
 * Eigen is also using column-major access. But if you need row-major,
 * there is a macro for that too (see below).
 * DBGCHECK is here to make sure we don't mess something up.
 * DBGCHECK is only active if NDEBUG is not defined. */
#define MAT(M, row, column, rows_total, cols_total) \
    M[(((row)-1) + ((column)-1)*(rows_total)) + \
    DBGCHECK(row, column, rows_total, cols_total, __LINE__)] /* column-major */
/* row-major access: */
#if 0
#define MAT(M, row, column, rows_total, cols_total) \
    M[(((column)-1) + ((row)-1)*(cols_total)) + \
    DBGCHECK(row, column, rows_total, cols_total, __LINE__)]
#endif

/* THIS FUNCTION USES A MODIFICATION OF THE SIMPLEX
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
/* ---------------------------------------------------------------------------
 * The linear program
 * ------------------
 *
 * The constrained l1 problem
 *
 *     minimize ||b - A*x||_1   subject to   C*x = d,  E*x <= f
 *
 * is posed as a linear program by splitting x into a difference of two
 * non negative vectors and giving every constraint row a pair of slack
 * variables ([BR78] eq. (6), [552] eq. (5)):
 *
 *     minimize   e(u+v) + M e'(u'+v') + M e'' v''
 *     subject to A(x' - x'') + u  - v  = b
 *                C(x' - x'') + u' - v' = d
 *                E(x' - x'') + u''- v''= f
 *                x', x'', u, v, u', v', u'', v'' >= 0
 *
 * with x = x' - x''. The vectors u', v' and v'' are artificial: they carry
 * the large cost M and have to be driven to zero before the l1 objective
 * e(u+v) means anything. This implementation does not use a literal big M --
 * it runs the usual two phase method instead, so an artificial part simply
 * has cost 1 while phase 1 minimizes e'(u'+v') + e'' v'', and cost 0
 * afterwards ([BR78] section 2). If that phase 1 optimum is positive, the
 * constraints have no common solution and KODE=1 is returned.
 *
 * An initial basic feasible solution is available for free: u_i, u'_i and
 * u''_i, or the corresponding v when a right hand side is negative. That
 * corresponds to the starting approximation x = 0.
 *
 * The condensed simplex tableau
 * -----------------------------
 *
 * Only n+1 columns are needed rather than one per variable, because the
 * columns of u, v, u', v', u'' and v'' are +-1 unit vectors and need not be
 * stored ([BR78] section 2, "the condensed form ... can be applied to just
 * n+1 columns").
 *
 * The solver works on the single array Q, laid out exactly as in Table 1 of
 * [BR78]. With klm = k+l+m constraint rows and n unknowns:
 *
 *                col 1 .. n        col n+1     col n+2
 *              +-----------------+-----------+-----------+
 *   row 1..klm | constraint rows | r  (rhs)  | row label |
 *              +-----------------+-----------+-----------+
 *   row klm+1  | marginal costs of the current phase      |
 *              +-----------------+-----------+-----------+
 *   row klm+2  | column labels   |
 *              +-----------------+
 *
 * Variables are numbered 1..n+klm:
 *
 *   1     .. n       the unknowns x_j
 *   n+1   .. n+k     the u_i / v_i of the rows of A
 *   n+k+1 .. n+k+l   the u'_i / v'_i of the rows of C   (artificial)
 *   n+k+l+1 .. n+klm the u''_i / v''_i of the rows of E
 *
 * Every variable exists as a positive and a negative part (x' and x'' in the
 * paper). A label is the variable number, and its sign says which of the two
 * parts currently sits in the basis: a negative label means the negative part.
 *
 * CU/IU hold the two parts side by side: index 1 is the positive part, index 2
 * the negative one. CU is the cost of that part in the current phase, IU flags
 * it as artificial, i.e. as carrying the large cost M of the paper. Artificial
 * parts are what phase 1 drives out of the basis, and they are also how the
 * implicit sign restrictions of KODE=1 are expressed.
 * ------------------------------------------------------------------------- */

/* Tableau element (1-based, as in the FORTRAN original). */
#define TAB(row, col) MAT(q, row, col, qrows, qcols)

/* Cost and artificial flag of the positive/negative part of variable `var`. */
#define COST_POS(var) MAT(cu, 1, var, 2, nklmd)
#define COST_NEG(var) MAT(cu, 2, var, 2, nklmd)
#define ART_POS(var)  MAT(iu, 1, var, 2, nklmd)
#define ART_NEG(var)  MAT(iu, 2, var, 2, nklmd)

/**
 * Reads the solution out of the final tableau.
 *
 * A basis variable in row i has the value that sits in the r column of that
 * row, negated when the label says the negative part is basic. Variables
 * 1..n are the unknowns, the rest are the u/v of the constraint rows and
 * therefore the residuals. The minimum sum of absolute residuals is the sum
 * of the r column over the rows whose basis variable belongs to A.
 */
#ifndef MATLAB_MEX_FILE
template <typename real>
#endif
static void cl1_extract_solution(const real *q, int qrows, int qcols,
                                 int num_x, int num_rows, int rhs_col,
                                 int label_col, int last_a_var,
                                 real *x, real *res, real *error)
{
    const int first_a_var = num_x + 1;
    double sum = 0.0; /* accumulated in double even in the float version */
    int i, j;

    /* qcols is only read by the bounds check inside MAT(), which compiles
       away under NDEBUG */
    (void)qcols;

    for (j = 1; j <= num_x; ++j)
    {
        x[j-1] = 0;
    }
    for (i = 1; i <= num_rows; ++i)
    {
        res[i-1] = 0;
    }

    for (i = 1; i <= num_rows; ++i)
    {
        int label = (int)TAB(i, label_col);
        real sign = 1.0;

        if (label < 0)
        {
            label = -label;
            sign = (real)(-1.0);
        }

        if (label <= num_x)
        {
            x[label-1] = sign * TAB(i, rhs_col);
        }
        else
        {
            res[label - num_x - 1] = sign * TAB(i, rhs_col);
            if (label >= first_a_var && label <= last_a_var)
            {
                sum += (double)TAB(i, rhs_col);
            }
        }
    }

    *error = (real)sum;
}

/**
 * The solver itself.
 *
 * Only KODE, ITER and ERROR are written, so unlike the published FORTRAN --
 * where every argument is passed by reference, and unlike the f2c output that
 * turned each of them into a pointer -- the read-only scalars are taken by
 * value. That also lets the compiler keep them in registers: a write through
 * `int *iu` may alias a `const int *` argument, so with pointers the
 * dimensions had to be reloaded inside the innermost loops.
 *
 * The exported cl1_c_double() / cl1_c_float() keep the original pointer
 * signature.
 */
#ifndef MATLAB_MEX_FILE
template <typename real>
#endif
static void cl1(int k, int l, int m, int n,
                int klmd, int klm2d, int nklmd, int n2d, real *q,
                int *kode, real toler, int *iter, real *x,
                real *res, real *error, real *cu, int *iu, int *s)
{
    const int qrows = klm2d;
    const int qcols = n2d;

    /* KLMD is part of the published interface (it is the declared size of RES
       and S), but this implementation never needs the bound itself. NKLMD and
       QCOLS are only read by the bounds check inside MAT(), which compiles
       away under NDEBUG. */
    (void)klmd;
    (void)nklmd;
    (void)qcols;

    /* --- problem dimensions (K, L, M, N of the published algorithm) --- */
    const int num_x         = n;             /* unknowns                  */
    const int num_a_rows    = k;             /* rows of A                 */
    const int num_rows      = k + l + m;   /* klm: all constraint rows  */

    /* --- tableau geometry --- */
    const int rhs_col       = num_x + 1;      /* the r column              */
    const int label_col     = num_x + 2;      /* row labels                */
    const int cost_row      = num_rows + 1;   /* marginal costs            */
    const int label_row     = num_rows + 2;   /* column labels             */

    /* --- variable numbering (see the layout comment above) --- */
    const int first_a_var    = num_x + 1;
    const int last_a_var     = num_x + num_a_rows;
    const int first_eq_var   = last_a_var + 1;
    const int last_eq_var    = last_a_var + l;
    const int first_ineq_var = last_eq_var + 1;
    const int num_vars       = num_x + num_rows;

    const int max_iter = *iter; /* ITER is an upper bound on entry */

    int  phase;                 /* 1 or 2                                   */
    int  first_active_col = 1;  /* columns below this one are frozen        */
    int  num_artificials  = 0;  /* artificial rows, held in rows 1..this    */
    int  entering_col     = 0;
    int  leaving_row      = 0;
    real pivot            = 0;
    int  i, j;

    /* [BR78] section 2, final modification: while this flag is set, only
       the columns of the unknowns may enter the basis. "Typically, many of
       these vectors are present in the final simplex basis, and
       computational experience indicates that forcing them into the basis
       in this manner substantially reduces the number of iterations
       required." The restriction is dropped once no such column improves
       the objective any more. */
    int force_x_columns = 1;

    *iter = 0;

    /* ------------------------------------------------------------------
     * Set up the labels, and make every right hand side non negative.
     * A row with a negative r is negated as a whole, which amounts to
     * starting with v_i rather than u_i in the basis for that row.
     * ------------------------------------------------------------------ */
    for (j = 1; j <= num_x; ++j)
    {
        TAB(label_row, j) = (real)j;
    }
    for (i = 1; i <= num_rows; ++i)
    {
        TAB(i, label_col) = (real)(num_x + i);

        /* written as !(r >= 0) rather than (r < 0) so that a NaN right hand
           side takes the same branch as in the original code */
        if (!(TAB(i, rhs_col) >= 0.0))
        {
            for (j = 1; j <= label_col; ++j)
            {
                TAB(i, j) = -TAB(i, j);
            }
        }
    }

    /* ------------------------------------------------------------------
     * Phase 1 costs. Both parts of an equality row variable are artificial;
     * of an inequality row variable only the negative part is, because
     * E*x <= f only needs a surplus variable to be driven out.
     * ------------------------------------------------------------------ */
    phase = 2;
    for (j = 1; j <= num_vars; ++j)
    {
        COST_POS(j) = (real)0.0;
        COST_NEG(j) = (real)0.0;
        ART_POS(j)  = 0;
        ART_NEG(j)  = 0;
    }

    if (l != 0)
    {
        for (j = first_eq_var; j <= last_eq_var; ++j)
        {
            COST_POS(j) = (real)1.0;
            COST_NEG(j) = (real)1.0;
            ART_POS(j)  = 1;
            ART_NEG(j)  = 1;
        }
        phase = 1; /* equality constraints always need a phase 1 */
    }

    if (m != 0)
    {
        for (j = first_ineq_var; j <= num_vars; ++j)
        {
            COST_NEG(j) = (real)1.0;
            ART_NEG(j)  = 1;
            /* a row that had to be negated above starts infeasible */
            if (TAB(j - num_x, label_col) < 0)
            {
                phase = 1;
            }
        }
    }

    /* ------------------------------------------------------------------
     * KODE=1: implicit sign restrictions, expressed by making the
     * disallowed part of a variable artificial. X(j) and RES(i) carry
     * -1 / 0 / +1 on entry for this.
     * ------------------------------------------------------------------ */
    if (*kode != 0)
    {
        for (j = 1; j <= num_x; ++j)
        {
            /* the three way test is kept as in the original so that a NaN
               restriction behaves identically */
            if (x[j-1] < 0.0)
            {
                /* x_j <= 0: forbid its positive part */
                COST_POS(j) = (real)1.0;
                ART_POS(j)  = 1;
            }
            else if (x[j-1] == 0)
            {
                /* unrestricted */
            }
            else
            {
                /* x_j >= 0: forbid its negative part */
                COST_NEG(j) = (real)1.0;
                ART_NEG(j)  = 1;
            }
        }

        for (j = 1; j <= num_a_rows; ++j)
        {
            const int var = j + num_x;

            if (res[j-1] < 0)
            {
                /* residual j <= 0 */
                COST_POS(var) = (real)1.0;
                ART_POS(var)  = 1;
                if (TAB(j, label_col) > 0)
                {
                    phase = 1;
                }
            }
            else if (res[j-1] == 0)
            {
                /* unrestricted */
            }
            else
            {
                /* residual j >= 0 */
                COST_NEG(var) = (real)1.0;
                ART_NEG(var)  = 1;
                if (TAB(j, label_col) < 0)
                {
                    phase = 1;
                }
            }
        }
    }

    /* ==================================================================
     * Main loop. One pass of the outer loop runs the simplex to optimality
     * for the cost vector of the current phase; reaching the optimum of
     * phase 1 sets up the phase 2 costs and starts another pass.
     * ================================================================== */
    {
        int setup_phase2 = (phase == 2);

        for (;;)
        {
            if (setup_phase2)
            {
                /* ------------------------------------------------------
                 * Phase 2 costs: only the u/v of the rows of A are paid
                 * for, which is the l1 objective sum|b - Ax|.
                 * ------------------------------------------------------ */
                phase = 2;
                for (j = 1; j <= num_vars; ++j)
                {
                    COST_POS(j) = 0;
                    COST_NEG(j) = 0;
                }
                for (j = first_a_var; j <= last_a_var; ++j)
                {
                    COST_POS(j) = (real)1.0;
                    COST_NEG(j) = (real)1.0;
                }

                /* Artificial variables that are still basic at the end of
                   phase 1 (a rank deficient C leaves them at zero level)
                   are collected in the leading rows, where the pivot rule
                   below can drive them out one at a time. */
                for (i = 1; i <= num_rows; ++i)
                {
                    int label = (int)TAB(i, label_col);
                    int still_artificial;

                    if (label > 0)
                    {
                        still_artificial = (ART_POS(label) != 0);
                        if (still_artificial)
                        {
                            COST_POS(label) = 0;
                        }
                    }
                    else
                    {
                        label = -label;
                        still_artificial = (ART_NEG(label) != 0);
                        if (still_artificial)
                        {
                            COST_NEG(label) = 0;
                        }
                    }

                    if (!still_artificial)
                    {
                        continue;
                    }

                    ++num_artificials;
                    for (j = 1; j <= label_col; ++j)
                    {
                        real tmp = TAB(num_artificials, j);
                        TAB(num_artificials, j) = TAB(i, j);
                        TAB(i, j) = tmp;
                    }
                }

                setup_phase2 = 0;
            }

            /* --------------------------------------------------------------
             * Marginal (reduced) costs of the active columns.
             *
             * This is the cost row of Table 1 in [BR78]: for each column the
             * cost of the basis expressed in that column, minus the cost of
             * the column's own variable. It is recomputed from scratch here
             * rather than updated, because the phase has just changed and
             * with it every cost. Inside the simplex loop the Gauss-Jordan
             * step keeps this row up to date incrementally.
             *
             * The inner sum accumulates in double even in the float
             * instantiation. That is deliberate and must not be "cleaned
             * up": it is what keeps the single precision version usable.
             * -------------------------------------------------------------- */
            for (j = first_active_col; j <= rhs_col; ++j)
            {
                double sum = 0; /* double even in the float version */

                for (i = 1; i <= num_rows; ++i)
                {
                    const int label = (int)TAB(i, label_col);
                    const real basis_cost =
                        (label < 0) ? COST_NEG(-label) : COST_POS(label);

                    sum += (double)TAB(i, j) * (double)basis_cost;
                }
                TAB(cost_row, j) = (real)sum;
            }
            /* This is DO 230 J=JS,N of the published FORTRAN. Note that it
               carries no `IF (JS.GT.N)` guard, unlike the loop that follows
               it -- and first_active_col does reach n+1 in practice, once
               every column has been frozen. Under FORTRAN 77 (and hence in
               f2c output and here) such a loop simply does not run, which is
               plainly what was meant. Under the FORTRAN 66 rule that a DO
               body always executes at least once, it would run with j = n+1,
               read the uninitialised Q(KLM2,N+1) as a variable label and
               index CU out of bounds with it. So do not "restore" the
               original loop bounds here: the zero trip behaviour is the
               correct one. */
            for (j = first_active_col; j <= num_x; ++j)
            {
                const int label = (int)TAB(label_row, j);
                const real own_cost =
                    (label < 0) ? COST_NEG(-label) : COST_POS(label);

                TAB(cost_row, j) -= own_cost;
            }

            /* ==========================================================
             * Simplex iterations for the current cost vector.
             * ========================================================== */
            for (;;)
            {
                real best_cost = 0.0;
                int  found_entering = 0;

                /* ------------------------------------------------------
                 * Determine the vector to enter the basis.
                 *
                 * [BR78] section 2: "the vector to enter the basis is
                 * chosen as that with the largest nonnegative marginal
                 * cost". A condensed column stands for both parts of its
                 * variable at once, so the marginal cost of entering with
                 * the opposite sign (cost_neg) is weighed up as well; the
                 * relation between the two is the -zu - cu(1) - cu(2) of
                 * the published code. A part that is currently artificial
                 * must not enter.
                 * ------------------------------------------------------ */
                if (first_active_col <= num_x)
                {
                    for (j = first_active_col; j <= num_x; ++j)
                    {
                        real cost_pos = TAB(cost_row, j);
                        real cost_neg;
                        int  label = (int)TAB(label_row, j);

                        if (label > 0)
                        {
                            cost_neg = -cost_pos - COST_POS(label)
                                                 - COST_NEG(label);
                        }
                        else
                        {
                            label = -label;
                            cost_neg = cost_pos;
                            cost_pos = -cost_pos - COST_POS(label)
                                                 - COST_NEG(label);
                        }

                        /* early on, only the columns of the unknowns */
                        if (force_x_columns == 1 && label > num_x)
                        {
                            continue;
                        }

                        /* the comparisons are written as !(a <= b) to keep
                           the original behaviour for NaN */
                        if (ART_POS(label) != 1 && !(cost_pos <= best_cost))
                        {
                            best_cost = cost_pos;
                            entering_col = j;
                        }
                        if (ART_NEG(label) != 1 && !(cost_neg <= best_cost))
                        {
                            best_cost = cost_neg;
                            entering_col = j;
                        }
                    }

                    if (!(best_cost <= toler))
                    {
                        found_entering = 1;
                    }
                }

                if (!found_entering)
                {
                    /* --------------------------------------------------
                     * No improving column: test for optimality.
                     * -------------------------------------------------- */
                    if (force_x_columns != 0)
                    {
                        if (phase == 1 && TAB(cost_row, rhs_col) <= toler)
                        {
                            setup_phase2 = 1;
                            break; /* phase 1 done, set up phase 2 */
                        }
                        /* release the restriction and look again, now
                           including the u/v columns */
                        force_x_columns = 0;
                        continue;
                    }

                    if (phase == 1)
                    {
                        if (TAB(cost_row, rhs_col) <= toler)
                        {
                            setup_phase2 = 1;
                            break;
                        }
                        /* the phase 1 objective stayed positive: the
                           constraints cannot all be satisfied */
                        *kode = 1;
                        cl1_extract_solution(q, qrows, qcols, num_x, num_rows,
                                             rhs_col, label_col, last_a_var,
                                             x, res, error);
                        return;
                    }

                    *kode = 0;
                    cl1_extract_solution(q, qrows, qcols, num_x, num_rows,
                                         rhs_col, label_col, last_a_var,
                                         x, res, error);
                    return;
                }

                /* The winning marginal cost may have belonged to the
                   negative part of the variable. The condensed tableau has
                   no separate column for that part, so the column is
                   negated instead. */
                if (TAB(cost_row, entering_col) != best_cost)
                {
                    for (i = 1; i <= label_row; ++i)
                    {
                        TAB(i, entering_col) *= (real)(-1.0);
                    }
                    TAB(cost_row, entering_col) = best_cost;
                }

                /* ------------------------------------------------------
                 * Choose the row to leave the basis.
                 * ------------------------------------------------------ */
                {
                    int have_pivot = 0;

                    /* An artificial variable can survive phase 1 at zero
                       level when C is rank deficient ([552], Example 2:
                       "The 3 x 5 matrix C is of rank 2, which causes one
                       artificial vector to remain in the basis at the end
                       of phase 1"). Those rows were gathered at the top of
                       the tableau, and phase 2 drives them out first, on
                       the largest available pivot for stability. This is
                       the "adaptation of a standard device" that [552]
                       mentions for rank deficient problems. */
                    if (phase != 1 && num_artificials != 0)
                    {
                        real best_abs = 0.0;
                        int  best_row = 0;

                        for (i = 1; i <= num_artificials; ++i)
                        {
                            const real z = fabs(TAB(i, entering_col));

                            if (!(z <= best_abs))
                            {
                                best_abs = z;
                                best_row = i;
                            }
                        }

                        if (!(best_abs <= toler))
                        {
                            for (j = 1; j <= label_col; ++j)
                            {
                                real tmp = TAB(num_artificials, j);
                                TAB(num_artificials, j) = TAB(best_row, j);
                                TAB(best_row, j) = tmp;
                            }
                            leaving_row = num_artificials;
                            --num_artificials;
                            pivot = TAB(leaving_row, entering_col);
                            have_pivot = 1;
                        }
                    }

                    if (!have_pivot)
                    {
                        /* ----------------------------------------------
                         * Ratio test: collect every row that limits how far
                         * the entering variable can grow.
                         *
                         * RES and S are borrowed as scratch here, which is
                         * why [552] documents them as workspace of size
                         * KLMD: RES holds the ratio of a candidate row and
                         * S its row index. Both are overwritten with the
                         * real output in cl1_extract_solution() at the end.
                         *
                         * The candidates are not sorted. Each pass takes
                         * the smallest remaining ratio and removes it by
                         * moving the last entry into its slot, because the
                         * bypass rule below usually consumes several of
                         * them within one iteration.
                         * ---------------------------------------------- */
                        int num_candidates = 0;

                        for (i = 1; i <= num_rows; ++i)
                        {
                            const real z = TAB(i, entering_col);

                            if (!(z <= toler))
                            {
                                ++num_candidates;
                                res[num_candidates-1] = TAB(i, rhs_col) / z;
                                s[num_candidates-1] = i;
                            }
                        }

                        for (;;)
                        {
                            real min_ratio;
                            int  at;
                            int  label;
                            int  do_pivot;

                            if (num_candidates <= 0)
                            {
                                /* nothing left to pivot on */
                                *kode = 2;
                                cl1_extract_solution(q, qrows, qcols, num_x,
                                                     num_rows, rhs_col,
                                                     label_col, last_a_var,
                                                     x, res, error);
                                return;
                            }

                            min_ratio   = res[0];
                            leaving_row = s[0];
                            at          = 1;

                            if (num_candidates > 1)
                            {
                                for (i = 2; i <= num_candidates; ++i)
                                {
                                    if (!(res[i-1] >= min_ratio))
                                    {
                                        at          = i;
                                        min_ratio   = res[i-1];
                                        leaving_row = s[i-1];
                                    }
                                }
                                /* drop the chosen candidate by moving the
                                   last one into its slot */
                                res[at-1] = res[num_candidates-1];
                                s[at-1]   = s[num_candidates-1];
                            }
                            --num_candidates;

                            pivot = TAB(leaving_row, entering_col);
                            label = (int)TAB(leaving_row, label_col);
                            do_pivot = 0;

                            /* A basis variable whose opposite part is
                               artificial must not simply change sign, so
                               it is pivoted out for real. */
                            if (phase != 1)
                            {
                                if (label < 0)
                                {
                                    do_pivot = (ART_POS(-label) == 1);
                                }
                                else
                                {
                                    do_pivot = (ART_NEG(label) == 1);
                                }
                            }

                            if (!do_pivot)
                            {
                                const int  var = abs(label);
                                const real cost_sum = COST_POS(var)
                                                    + COST_NEG(var);

                                if (TAB(cost_row, entering_col)
                                        - pivot * cost_sum <= toler)
                                {
                                    do_pivot = 1;
                                }
                                else
                                {
                                    /* ------------------------------------
                                     * Bypass an intermediate vertex.
                                     *
                                     * This is the main modification of
                                     * [BR78] section 2: the vector to leave
                                     * the basis is "chosen from among all
                                     * the basic vectors by selecting that
                                     * which causes the maximum reduction in
                                     * the objective function", which lets
                                     * several neighbouring simplex vertices
                                     * be passed in a single iteration.
                                     *
                                     * The objective is still decreasing
                                     * beyond this candidate, so rather than
                                     * pivoting we let its basis variable
                                     * pass through zero and come out the
                                     * other side: the row and its label
                                     * change sign (u_i becomes v_i), the
                                     * cost row is corrected by the cost of
                                     * that swap, and the next smallest
                                     * ratio is examined. Only when the
                                     * reduction would stop does the loop
                                     * below pivot for real.
                                     * ------------------------------------ */
                                    for (j = first_active_col; j <= rhs_col; ++j)
                                    {
                                        const real z = TAB(leaving_row, j);

                                        TAB(cost_row, j) -= z * cost_sum;
                                        TAB(leaving_row, j) = -z;
                                    }
                                    TAB(leaving_row, label_col) *= (real)(-1.0);
                                    continue;
                                }
                            }

                            break; /* pivot on (leaving_row, entering_col) */
                        }
                    }
                }

                /* ------------------------------------------------------
                 * Gauss-Jordan elimination on the chosen pivot.
                 * ------------------------------------------------------ */
                if (*iter >= max_iter)
                {
                    *kode = 3;
                    cl1_extract_solution(q, qrows, qcols, num_x, num_rows,
                                         rhs_col, label_col, last_a_var,
                                         x, res, error);
                    return;
                }
                ++(*iter);

                for (j = first_active_col; j <= rhs_col; ++j)
                {
                    if (j != entering_col)
                    {
                        TAB(leaving_row, j) /= pivot;
                    }
                }
                for (j = first_active_col; j <= rhs_col; ++j)
                {
                    if (j != entering_col)
                    {
                        const real factor = -TAB(leaving_row, j);

                        for (i = 1; i <= cost_row; ++i)
                        {
                            if (i != leaving_row)
                            {
                                TAB(i, j) += factor * TAB(i, entering_col);
                            }
                        }
                    }
                }
                {
                    const real neg_pivot = -pivot;

                    for (i = 1; i <= cost_row; ++i)
                    {
                        if (i != leaving_row)
                        {
                            TAB(i, entering_col) /= neg_pivot;
                        }
                    }
                }
                TAB(leaving_row, entering_col) = (real)(1.0) / pivot;

                /* the entering and the leaving variable trade places */
                {
                    const real tmp = TAB(leaving_row, label_col);
                    int freed_var;

                    TAB(leaving_row, label_col) = TAB(label_row, entering_col);
                    TAB(label_row, entering_col) = tmp;
                    freed_var = (int)fabs(tmp);

                    /* If both parts of the variable that just left the
                       basis are artificial, it can never usefully return.
                       Its column is swapped down to first_active_col and
                       that boundary is advanced, so the column drops out of
                       every subsequent loop -- the condensed equivalent of
                       deleting an artificial column from the tableau. */
                    if (ART_POS(freed_var) != 0 && ART_NEG(freed_var) != 0)
                    {
                        for (i = 1; i <= label_row; ++i)
                        {
                            real z = TAB(i, entering_col);

                            TAB(i, entering_col) = TAB(i, first_active_col);
                            TAB(i, first_active_col) = z;
                        }
                        ++first_active_col;
                    }
                }
            }
        }
    }
}

#undef TAB
#undef COST_POS
#undef COST_NEG
#undef ART_POS
#undef ART_NEG

#ifndef MATLAB_MEX_FILE
void cl1_c_float(int k, int l, int m, int n,
                 int klmd, int klm2d, int nklmd, int n2d, float *q,
                 int *kode, float toler, int *iter, float *x,
                 float *res, float *error, float *cu, int *iu, int *s)
{
    cl1<float>(k, l, m, n, klmd, klm2d, nklmd, n2d,
               q, kode, toler, iter, x, res, error, cu, iu, s);
}

void cl1_c_double(int k, int l, int m, int n,
                  int klmd, int klm2d, int nklmd, int n2d, double *q,
                  int *kode, double toler, int *iter, double *x,
                  double *res, double *error, double *cu, int *iu, int *s)
{
    cl1<double>(k, l, m, n, klmd, klm2d, nklmd, n2d,
                q, kode, toler, iter, x, res, error, cu, iu, s);
}
#endif

/******************************************************************************
 * EIGEN MATH LIBRARY INTERFACE (optional)
 ******************************************************************************/

#ifndef MATLAB_MEX_FILE

#ifdef ENABLE_EIGEN_CPP_INTERFACE
template <typename T>
static cl1_result_t cl1_eigen(
    const Matrix<T, Dynamic, Dynamic>& A,
    const Matrix<T, Dynamic, 1>& B,
    Matrix<T, Dynamic, 1>& X,
    const Matrix<T, Dynamic, Dynamic>* C,
    const Matrix<T, Dynamic, 1>* D,
    const Matrix<T, Dynamic, Dynamic>* E,
    const Matrix<T, Dynamic, 1>* F,
    T tolerance,
    int maxiter,
    Matrix<T, Dynamic, 1>* residuals)
{
    if (tolerance <= 0)
    {
        if (sizeof(T) == sizeof(float))
        {
            tolerance = (T)DEFAULT_TOLERANCE_FLOAT;
        }
        else
        {
            tolerance = (T)DEFAULT_TOLERANCE;
        }
    }

    const int k = (int)A.rows();
    const int n = (int)A.cols();
    const int l = (C && D) ? (int)C->rows() : 0;
    const int m = (E && F) ? (int)E->rows() : 0;
    const int klmd = k + l + m;
    const int klm2d = k + l + m + 2;
    const int nklmd = n + k + l + m + 2;
    const int n2d = n + 2;

    if ((k < 1) || (n < 1) || (B.rows() != k))
    {
        return CL1_MATRIX_DIM_INVALID;
    }
    if (C && D)
    {
        if (C->rows() != D->rows() || C->rows() < 1 ||
            C->cols() != n || D->cols() != 1)
        {
            return CL1_MATRIX_DIM_INVALID;
        }
    }
    if (E && F)
    {
        if (E->rows() != F->rows() || E->rows() < 1 ||
            E->cols() != n || F->cols() != 1)
        {
            return CL1_MATRIX_DIM_INVALID;
        }
    }

    if (maxiter <= 0)
    {
        maxiter = 10*(k+l+m); /* default max. iterations */
    }

    Matrix<T, Dynamic, Dynamic> Q(klm2d, n2d);
    Matrix<T, Dynamic, Dynamic> X2d(n2d, 1); /* unknown vector for cl1() */

    Q.setZero();
    Q.block(0,   0, k, n) = A;
    Q.block(0,   n, k, 1) = B;
    if (C && D)
    {
        Q.block(k, 0, l, n) = *C;
        Q.block(k, n, l, 1) = *D;
    }
    if (E && F)
    {
        Q.block(k + l, 0, m, n) = *E;
        Q.block(k + l, n, m, 1) = *F;
    }

    Matrix<T, Dynamic, Dynamic> R(klmd, 1); /* residuals */
    Matrix<T, 2, Dynamic> CU(2, nklmd);
    Matrix<int, 2, Dynamic> IU(2, nklmd);
    Matrix<int, Dynamic, 1> S(klmd, 1);

    X2d.setZero();
    R.setZero();
    CU.setZero();
    IU.setZero();
    S.setZero();

    int kode = 0;
    T error;

    cl1<T>(k,
           l,
           m,
           n,
           klmd,
           klm2d,
           nklmd,
           n2d,
           Q.data(),
           &kode,
           tolerance,
           &maxiter,
           X2d.data(),
           R.data(),
           &error,
           CU.data(),
           IU.data(),
           S.data());

    if (residuals)
    {
        *residuals = R;
    }
    X = X2d.block(0, 0, n, 1);

    return (cl1_result_t)kode;
}

cl1_result_t cl1_float(
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>& A,
    const Eigen::Matrix<float, Eigen::Dynamic, 1>& B,
    Eigen::Matrix<float, Eigen::Dynamic, 1>& X,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>* C,
    const Eigen::Matrix<float, Eigen::Dynamic, 1>* D,
    const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>* E,
    const Eigen::Matrix<float, Eigen::Dynamic, 1>* F,
    float tolerance,
    int maxiter,
    Eigen::Matrix<float, Eigen::Dynamic, 1>* residuals)
{
    return cl1_eigen<float>(A, B, X, C, D, E, F, tolerance, maxiter, residuals);
}

cl1_result_t cl1_double(
    const Matrix<double, Dynamic, Dynamic>& A,
    const Matrix<double, Dynamic, 1>& B,
    Matrix<double, Dynamic, 1>& X,
    const Matrix<double, Dynamic, Dynamic>* C,
    const Matrix<double, Dynamic, 1>* D,
    const Matrix<double, Dynamic, Dynamic>* E,
    const Matrix<double, Dynamic, 1>* F,
    double tolerance,
    int maxiter,
    Matrix<double, Dynamic, 1>* residuals)
{
    return cl1_eigen<double>(A, B, X, C, D, E, F, tolerance, maxiter, residuals);
}
#endif /* ENABLE_EIGEN_CPP_INTERFACE */

#endif

/******************************************************************************
 * MATLAB MEX INTERFACE (optional)
 ******************************************************************************/

#ifdef MATLAB_MEX_FILE

/* Helper function to copy matrix "in" to matrix "out"
 * at position out_pos_m,n.
 *
 * MATLAB syntax would be:
 * out(out_pos_m:out_pos_m+in_m, out_pos_n:out_pos_n+in_n) = in;
 *
 * in: input matrix
 * in_m: number of rows in "in"
 * in_n: number of columns in "in"
 * out: pointer to output matrix
 * out_m: number of rows in "out"
 * out_n: number of columns in "out"
 * out_pos_m: target location in out
 * out_pos_n: target location in out
 */
static void copymatrix(const double* in, int in_m, int in_n,
                       double* out, int out_m, int out_n,
                       int out_pos_m, int out_pos_n)
{
    if (in_m == 0 || in_n == 0 || in == NULL)
    {
        return; /* ignore empty input matrices */
    }

    /* don't ignore broken input */
    if (out_pos_m + in_m > out_m || out_pos_n + in_n > out_n ||
        in_m > out_m || in_n > out_n || in_m < 0 || in_n < 0)
    {
        mexErrMsgIdAndTxt("JanZwiener:cl1norm:dimension",
                          "Matrix size mismatch");
        return;
    }

    int i, j;
    for (j=0;j<in_n;j++) /* for each column */
    {
        for (i=0;i<in_m;i++) /* for each row */
        {
            MAT(out, i+out_pos_m+1, j+out_pos_n+1, out_m, out_n) =
                MAT(in, i+1, j+1, in_m, in_n);
        }
    }
}

/* The gateway function */
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    const int min_input = 2;
    real toler = (real)DEFAULT_TOLERANCE;
    int kode = 0; /* return value from cl1() function */
    int iter; /* max iterations for cl1.  */
    real err; /* minimum sum of residuals */
    int i;

    // 3 arguments are not valid (if C is given, D is also required).
    // 5 arguments are not valid (if E is given, F is also required).
    if(nrhs < min_input || nrhs == 3 || nrhs == 5) {
        mexErrMsgIdAndTxt(
        "JanZwiener:cl1norm:nrhs",
        "Linear Programming Simplex Solver.\n"
        "Usage: [x, res, info] = cl1norm(A, B, C, D, E, F, tol, maxiter);\n"
        "\n"
        "Input: A, B, C (optional), D (optional),"
        " E (optional), F (optional),\n"
        "tolerance (optional), maxiter (optional).\n"
        "A*x = B, C*x = D, E*x <= F\n"
        "C and D can be empty matrices [] and/or E and F"
        " can be empty matrices [].\n"
        "tolerance: A small positive tolerance. Default: 1e-9.\n"
        "maxiter: Maximum number of iterations for the algorithm.\n"
        "Output: x, residuals (optional), simplexinfo (optional)\n"
        "simplexinfo(1): 0 - optimal solution found. >=1 no solution found.\n"
        "simplexinfo(2): Minimum sum of absolute values of the residuals.\n"
        "simplexinfo(3): Number of simplex iterations.\n"
        "");
    }

    if(nlhs < 1) {
        mexErrMsgIdAndTxt("JanZwiener:cl1norm:nlhs",
                          "One output required.");
    }

    /* make sure the input arguments are real */
    for (i=0;i<nrhs;i++)
    {
        if( !mxIsDouble(prhs[i]) || mxIsComplex(prhs[i]) )
        {
            mexErrMsgIdAndTxt("JanZwiener:cl1norm:notReal",
                              "Input must be real.");
        }
    }

    const mxArray* mA = prhs[0];
    const mxArray* mB = prhs[1];
    const mxArray* mC = (nrhs >= 4) ? prhs[2] : NULL;
    const mxArray* mD = (nrhs >= 4) ? prhs[3] : NULL;
    const mxArray* mE = (nrhs >= 6) ? prhs[4] : NULL;
    const mxArray* mF = (nrhs >= 6) ? prhs[5] : NULL;

    int k = (int)mxGetM(mA);
    int n = (int)mxGetN(mA);
    int l = 0;
    int m = 0;

    if (nrhs >= 4)
    {
        l = (int)mxGetM(mC);
    }
    if (nrhs >= 6)
    {
        m = (int)mxGetM(mE);
    }
    if (nrhs >= 7)
    {
        toler = mxGetPr(prhs[6])[0];
    }
    if (nrhs >= 8)
    {
        iter = (int)mxGetPr(prhs[7])[0];
    }
    else
    {
        iter = 10*(k+l+m); /* default max. iterations */
    }

    const int klmd = k + l + m;
    const int klm2d = k + l + m + 2;
    const int nklmd = n + k + l + m + 2;
    const int n2d = n + 2;

    if (k < 1 || n < 1)
    {
        mexErrMsgIdAndTxt("JanZwiener:cl1norm:dimension",
                          "Matrix A empty.");
    }

    if ((int)mxGetM(mB) != k ||
        (int)mxGetN(mB) != 1)
    {
        mexErrMsgIdAndTxt("JanZwiener:cl1norm:dimension",
                          "B matrix dimension does not match A matrix.");
    }

    if (l > 0)
    {
        if ((int)mxGetN(mC) != n ||
            (int)mxGetM(mD) != l ||
            (int)mxGetN(mD) != 1)
        {
            mexErrMsgIdAndTxt("JanZwiener:cl1norm:dimension",
                              "Input dimension mismatch.");
        }
    }

    if (m > 0)
    {
        if ((int)mxGetN(mE) != n ||
            (int)mxGetM(mF) != m)
        {
            mexErrMsgIdAndTxt("JanZwiener:cl1norm:dimension",
                              "Input dimension mismatch.");
        }
    }

    // prepare input data
    mxArray* mQ      = mxCreateDoubleMatrix(klm2d, n2d,   mxREAL);
    mxArray* mX      = mxCreateDoubleMatrix(n2d,   1,     mxREAL);
    mxArray* mXsmall = mxCreateDoubleMatrix(n,     1,     mxREAL);
    mxArray* mRES    = mxCreateDoubleMatrix(klmd,  1,     mxREAL);
    mxArray* mCU     = mxCreateDoubleMatrix(2,     nklmd, mxREAL);
    int* AUI         = (int*)mxMalloc(2*nklmd*sizeof(int));
    int* outS        = (int*)mxMalloc(klmd*sizeof(int));
    double* AQ       = mxGetPr(mQ);
    double* AX       = mxGetPr(mX);
    double* AXsmall  = mxGetPr(mXsmall);
    double* ARES     = mxGetPr(mRES);
    double* ACU      = mxGetPr(mCU);
    const double* AA = mxGetPr(mA);
    const double* AB = mxGetPr(mB);
    const double* AC = mC ? mxGetPr(mC) : NULL;
    const double* AD = mD ? mxGetPr(mD) : NULL;
    const double* AE = mE ? mxGetPr(mE) : NULL;
    const double* AF = mF ? mxGetPr(mF) : NULL;

    // copy all the input matrices in the big Q matrix.
    //     +------+
    // Q = | A B  |
    //     | C D  |
    //     | E F  |
    //     |      |
    //     +------+
    copymatrix(AA, k, n, AQ, klm2d, n2d, 0,   0);
    copymatrix(AB, k, 1, AQ, klm2d, n2d, 0,   n);
    copymatrix(AC, l, n, AQ, klm2d, n2d, k,   0);
    copymatrix(AD, l, 1, AQ, klm2d, n2d, k,   n);
    copymatrix(AE, m, n, AQ, klm2d, n2d, k+l, 0);
    copymatrix(AF, m, 1, AQ, klm2d, n2d, k+l, n);

    // actual calculation
    cl1(k, l, m, n, klmd, klm2d, nklmd, n2d,
        AQ, &kode, toler, &iter, AX, ARES, &err, ACU, AUI, outS);

    /* X has additional fields for the cl1 function. we only need
     * the first n-values */
    copymatrix(AX, n, 1, AXsmall, n, 1, 0, 0);
    plhs[0] = mXsmall;

    /* return residuals? */
    if (nlhs > 1)
    {
        plhs[1] = mRES;
    }
    else
    {
        mxDestroyArray(mRES);
    }

    /* return dbg info? */
    if (nlhs > 2)
    {
        mxArray* mSIMPLEXINFO = mxCreateDoubleMatrix(3, 1, mxREAL);
        double* ASIMPLEXINFO  = mxGetPr(mSIMPLEXINFO);
        ASIMPLEXINFO[0] = (double)kode;
        ASIMPLEXINFO[1] = (double)err;
        ASIMPLEXINFO[2] = (double)iter;

        plhs[2] = mSIMPLEXINFO;
    }

    // cleanup
    mxDestroyArray(mX);
    mxDestroyArray(mQ);
    mxDestroyArray(mCU);
    mxFree(AUI);
    mxFree(outS);
}

#endif /* MATLAB_MEX_FILE */

/* @} */
