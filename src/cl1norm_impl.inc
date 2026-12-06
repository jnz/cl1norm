/**
 * @file cl1norm_impl.inc
 *
 * The solver kernel of cl1norm. NOT a standalone source file: it is included
 * by cl1norm.c once per floating point type (double and float), the C way of
 * writing the algorithm once and instantiating it twice. Do not compile it
 * on its own and do not include it anywhere else.
 *
 * The including file provides:
 *
 *   real          the floating point type of this instance (float/double)
 *   acc_real      the type of the sums over all tableau rows (see cl1norm.c)
 *   CL1_FN(name)  maps a base name to its typed name, e.g. name##_double
 *   MAT()         the 1-based, bounds checked matrix access macro
 *   CL1_DEFAULT_TOL  the default TOLER of this type for cl1_solve_*()
 *   CL1_CHECK_TOL    the relative tolerance of the result check in
 *                    cl1_solve_*() (see cl1_result_ok() below)
 *
 * Everything this file defines is #undef'd again at its end, so the second
 * inclusion starts from a clean slate.
 *
 * The parameters (in the conventions of Algorithm 552) are described in
 * cl1norm.h,
 * the literature references are in cl1norm.c.
 */

/* Typed names of this instance. The code below keeps the plain names it has
   always had, which keeps it readable and easy to compare with the history. */
#define cl1                  CL1_FN(cl1_c)
#define cl1_extract_solution CL1_FN(cl1_extract_solution)
#define cl1_solve            CL1_FN(cl1_solve)
#define cl1_copy_rows        CL1_FN(cl1_copy_rows)
#define cl1_check_rows       CL1_FN(cl1_check_rows)
#define cl1_result_ok        CL1_FN(cl1_result_ok)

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

/* Tableau element (1-based, as in the tableau of [BR78]). */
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
static void cl1_extract_solution(const real *q, int qrows, int qcols,
                                 int num_x, int num_rows, int rhs_col,
                                 int label_col, int last_a_var,
                                 real *x, real *res, real *error)
{
    acc_real sum = 0;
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
            /* label > num_x here: the u/v of a row of A up to last_a_var */
            if (label <= last_a_var)
            {
                sum += (acc_real)TAB(i, rhs_col);
            }
        }
    }

    *error = (real)sum;
}

/**
 * The solver itself.
 *
 * Only KODE, ITER and ERROR are written, so only those (and the arrays) are
 * pointers; the read-only scalars are taken by value. That also lets the compiler keep them in registers: a write through
 * `int *iu` may alias a `const int *` argument, so with pointers the
 * dimensions had to be reloaded inside the innermost loops.
 *
 * `cl1` is mapped to cl1_c_double() / cl1_c_float() at the top of this file,
 * so this is the exported function itself, not a static helper behind it.
 */
void cl1(int k, int l, int m, int n,
         int klmd, int klm2d, int nklmd, int n2d, real *q,
         int *kode, real toler, int *iter, real *x,
         real *res, real *error, real *cu, int *iu, int *s)
{
    const int qrows = klm2d;
    const int qcols = n2d;

    /* KLMD is part of the interface (it is the declared size of RES
       and S), but this implementation never needs the bound itself. NKLMD and
       QCOLS are only read by the bounds check inside MAT(), which compiles
       away under NDEBUG. */
    (void)klmd;
    (void)nklmd;
    (void)qcols;

    /* --- problem dimensions (K, L, M, N of the interface) --- */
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
           side takes the same branch as in the reference implementation */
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
            /* the three way test is kept as in the reference implementation
               so that a NaN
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
             * The sum is of type acc_real: double in the double instance, and
             * in the float instance float unless CL1_FLOAT_DOUBLE_ACCUMULATOR
             * asks for double accumulation (see
             * cl1norm.c for why that is not the default).
             * -------------------------------------------------------------- */
            for (j = first_active_col; j <= rhs_col; ++j)
            {
                acc_real sum = 0;

                for (i = 1; i <= num_rows; ++i)
                {
                    const int label = (int)TAB(i, label_col);
                    const real basis_cost =
                        (label < 0) ? COST_NEG(-label) : COST_POS(label);

                    sum += (acc_real)TAB(i, j) * (acc_real)basis_cost;
                }
                TAB(cost_row, j) = (real)sum;
            }
            /* This loop has no guard for first_active_col > num_x, unlike
               the one that follows -- and first_active_col does reach n+1 in
               practice, once every column has been frozen. The loop must
               then not run at all. A loop whose body always ran at least
               once would run with j = n+1, read the uninitialised label row
               entry of column n+1 as a variable label and index the cost
               arrays out of bounds with it. So keep this a plain for loop:
               the zero trip behaviour is the correct one. */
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
                 * the opposite sign (cost_neg) is weighed up as well:
                 * cost_neg = -cost_pos minus the costs of both parts of the
                 * variable. A part that is currently artificial must not
                 * enter.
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
                           the behaviour of the reference implementation
                           for NaN */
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
                            /* fabs() is exact, the cast back is lossless */
                            const real z = (real)fabs(TAB(i, entering_col));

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

/* ==========================================================================
 * Convenience interface (documented in cl1norm.h)
 *
 * The separate matrices are packed into the Q tableau of Algorithm 552
 * inside the workspace, cl1() runs on it, and the results are copied out.
 * The tableau is zeroed completely first, so x, res, error and the iteration
 * count are bit for bit those of cl1() on the same zero padded Q.
 *
 * Two things are added:
 *   - a row of E with f_i = +Inf is no constraint and is left out of the
 *     tableau (the simplex method can not handle an infinite right hand
 *     side: with equality constraints it would report "no feasible
 *     solution"); its residual is +Inf.
 *   - a check of an optimal result against the original data
 *     (cl1_result_ok()), which can turn CL1_OPT_SOL_FOUND into
 *     CL1_ROUNDING_ERRORS.
 * The low level cl1_c_*() has neither.
 * ========================================================================== */

/* v == +Inf, without math.h: v - v is 0 for every finite v, NaN for +-Inf
   (and NaN fails v > 0) */
#define CL1_IS_POS_INF(v) ((v) > 0 && !((v) - (v) == 0))

/**
 * Copies the rows x n matrix M and the right hand side v into the
 * column-major tableau q (columns 0..n-1 and n), from row row0 on. With
 * skip_pos_inf, rows with v_i = +Inf are left out. Returns the number of
 * rows copied.
 */
static int cl1_copy_rows(real *q, size_t qrows, int row0, int n,
                         const real *M, const real *v, int rows,
                         cl1_layout_t layout, int skip_pos_inf)
{
    int i, j;
    size_t dst = (size_t)row0;

    for (i = 0; i < rows; ++i)
    {
        if (skip_pos_inf && CL1_IS_POS_INF(v[i]))
        {
            continue;
        }
        for (j = 0; j < n; ++j)
        {
            q[dst + (size_t)j * qrows] = (layout == CL1_ROW_MAJOR)
                ? M[(size_t)i * (size_t)n + (size_t)j]
                : M[(size_t)i + (size_t)j * (size_t)rows];
        }
        q[dst + (size_t)n * qrows] = v[i];
        ++dst;
    }
    return (int)(dst - (size_t)row0);
}

#ifndef CL1_NO_RESULT_CHECK
/* |v|; fabs() would go through double, which costs soft-float calls on an
   FPU without double support */
#define CL1_ABS(v) ((v) < 0 ? -(v) : (v))

/**
 * Checks rows 0..rows-1 of M x against v and against the residuals r that
 * the solver reported for them. kind: 0 objective rows (A, b), 1 equality
 * constraints (C, d), 2 inequality constraints (E, f). The residual of each
 * row is recomputed from the original data and must
 *   - agree with r[i],
 *   - be zero (kind 1) or not negative (kind 2),
 * each within rtol * (|v_i| + max|x| * sum_j |M_ij|). The scale uses max|x|
 * rather than |x_j|, so that a zero computed as 1e-20 (and a row whose b_i
 * is zero) does not make the check fail.
 *
 * The comparisons are written so that a NaN (in x, or from overflow in the
 * products) fails them. For the objective
 * rows the sums of |residual| and of the row scales are accumulated, for the
 * check of the reported error. Returns 1 if all rows pass.
 */
static int cl1_check_rows(const real *M, const real *v, int rows, int n,
                          cl1_layout_t layout, const real *x, acc_real xmax,
                          const real *r, int kind, acc_real rtol,
                          acc_real *abs_sum, acc_real *scale_sum)
{
    int i, j;

    for (i = 0; i < rows; ++i)
    {
        acc_real rec = (acc_real)v[i];
        acc_real row_abs = 0;
        acc_real lim;

        for (j = 0; j < n; ++j)
        {
            const real mij = (layout == CL1_ROW_MAJOR)
                ? M[(size_t)i * (size_t)n + (size_t)j]
                : M[(size_t)i + (size_t)j * (size_t)rows];

            rec     -= (acc_real)mij * (acc_real)x[j];
            row_abs += CL1_ABS((acc_real)mij);
        }

        /* f_i = +Inf: no constraint, left out of the tableau by
           cl1_solve(), nothing to check, as long as the row itself is
           finite (a NaN f_i is not +Inf and fails the checks below) */
        if (kind == 2 && CL1_IS_POS_INF(v[i]))
        {
            if (!(row_abs - row_abs == 0))
            {
                return 0; /* Inf or NaN in that row of E */
            }
            continue;
        }

        lim = rtol * (CL1_ABS((acc_real)v[i]) + xmax * row_abs);

        if (!(CL1_ABS(rec - (acc_real)r[i]) <= lim))
        {
            return 0; /* the solver's residual does not match x */
        }
        if (kind == 1 && !(CL1_ABS(rec) <= lim))
        {
            return 0; /* C x = d violated */
        }
        if (kind == 2 && !(rec >= -lim))
        {
            return 0; /* E x <= f violated */
        }
        if (kind == 0)
        {
            *abs_sum   += CL1_ABS(rec);
            *scale_sum += lim;
        }
    }
    return 1;
}

/**
 * Plausibility check of an optimal result. When rounding errors have built
 * up in the tableau, cl1() can end with KODE=0 and a solution that is far
 * from optimal or even infeasible, while the residuals and the error it
 * reports are still those of the (damaged) tableau. Recomputing them from
 * the original data reveals that: they no longer agree with x.
 *
 * The cost is one product of [A; C; E] with x, about one simplex iteration.
 * The tolerance (CL1_CHECK_TOL, see cl1norm.c) is loose on purpose: the
 * check is there to catch a broken result, not to judge the accuracy of a
 * good one. It does not prove optimality.
 */
static int cl1_result_ok(int k, int l, int m, int n,
                         const real *A, const real *b,
                         const real *C, const real *d,
                         const real *E, const real *f,
                         cl1_layout_t layout,
                         const real *x, const real *r, real error)
{
    const acc_real rtol = (acc_real)CL1_CHECK_TOL;
    acc_real xmax = 0;
    acc_real abs_sum = 0;
    acc_real scale_sum = 0;
    int j;

    for (j = 0; j < n; ++j)
    {
        const acc_real a = CL1_ABS((acc_real)x[j]);

        if (a > xmax)
        {
            xmax = a;
        }
    }

    if (!cl1_check_rows(A, b, k, n, layout, x, xmax, r, 0, rtol,
                        &abs_sum, &scale_sum))
    {
        return 0;
    }
    if (l > 0 && !cl1_check_rows(C, d, l, n, layout, x, xmax, r + k, 1, rtol,
                                 NULL, NULL))
    {
        return 0;
    }
    if (m > 0 && !cl1_check_rows(E, f, m, n, layout, x, xmax, r + k + l, 2,
                                 rtol, NULL, NULL))
    {
        return 0;
    }
    /* the reported error is the sum of |b - A x| */
    return CL1_ABS((acc_real)error - abs_sum) <= scale_sum;
}

#undef CL1_ABS
#endif /* CL1_NO_RESULT_CHECK */

cl1_result_t cl1_solve(int k, int l, int m, int n,
                       const real *A, const real *b,
                       const real *C, const real *d,
                       const real *E, const real *f,
                       cl1_layout_t layout,
                       real tolerance, int max_iter,
                       real *x, real *res,
                       real *error, int *iterations,
                       real *work, size_t work_len,
                       int *iwork, size_t iwork_len)
{
    int    klmd, klm2d, nklmd, n2d;
    int    m_used = m;   /* rows of E in the tableau */
    int    kode = 0;
    int    iter;
    real   err  = 0;
    size_t qsize, i;
    real   *q, *x2, *r, *cu;
    int    *iu, *s;

    /* --- argument checks, before anything is written --- */
    if (k < 1 || n < 1 || l < 0 || m < 0 ||
        (long long)k + l + m + n + 2 > INT_MAX)
    {
        return CL1_MATRIX_DIM_INVALID;
    }
    if (A == NULL || b == NULL || x == NULL ||
        (l > 0 && (C == NULL || d == NULL)) ||
        (m > 0 && (E == NULL || f == NULL)) ||
        (layout != CL1_COL_MAJOR && layout != CL1_ROW_MAJOR))
    {
        return CL1_INVALID_ARGUMENT;
    }

    klmd  = k + l + m;
    klm2d = klmd + 2;
    nklmd = n + klmd + 2;
    n2d   = n + 2;

    /* CL1_WORK_LEN() must not wrap around (only conceivable with a 32 bit
       size_t), or the workspace check below would pass a too small buffer.
       Each of its terms is at most klm2d*n2d (a + b <= a*b for a, b >= 2),
       so it stays below 5*klm2d*n2d; the margin here is 8. */
    /* unreachable with a 64 bit size_t (the int check above bounds the
       product), so excluded from the coverage report */
    if ((size_t)klm2d > SIZE_MAX / 8 / (size_t)n2d) /* GCOVR_EXCL_BR_LINE */
    {
        return CL1_MATRIX_DIM_INVALID;               /* GCOVR_EXCL_LINE */
    }
    if (work == NULL || iwork == NULL ||
        work_len  < CL1_WORK_LEN(k, l, m, n) ||
        iwork_len < CL1_IWORK_LEN(k, l, m, n))
    {
        return CL1_WORKSPACE_TOO_SMALL;
    }

    /* --- carve the arrays of Algorithm 552 out of the workspace --- */
    qsize = (size_t)klm2d * (size_t)n2d;
    q  = work;
    x2 = q  + qsize;
    r  = x2 + n2d;
    cu = r  + klmd;
    iu = iwork;
    s  = iu + 2 * (size_t)nklmd;

    for (i = 0; i < CL1_WORK_LEN(k, l, m, n); ++i)
    {
        work[i] = 0;
    }
    for (i = 0; i < CL1_IWORK_LEN(k, l, m, n); ++i)
    {
        iwork[i] = 0;
    }

    /*     A b
       Q = C d
           E f   */
    (void)cl1_copy_rows(q, (size_t)klm2d, 0, n, A, b, k, layout, 0);
    if (l > 0)
    {
        (void)cl1_copy_rows(q, (size_t)klm2d, k, n, C, d, l, layout, 0);
    }
    if (m > 0)
    {
        m_used = cl1_copy_rows(q, (size_t)klm2d, k + l, n, E, f, m, layout, 1);
    }

    if (tolerance <= 0)
    {
        tolerance = (real)CL1_DEFAULT_TOL;
    }
    iter = (max_iter > 0) ? max_iter : 10 * klmd;

    /* klmd etc. only dimension the arrays inside cl1(), they may exceed
       k + l + m_used */
    cl1(k, l, m_used, n, klmd, klm2d, nklmd, n2d,
        q, &kode, tolerance, &iter, x2, r, &err, cu, iu, s);

    /* back to one residual per row of E; f_i - E_i x = +Inf for a row that
       was left out. Backwards, in place: a row never moves up. */
    if (m_used < m)
    {
        int src = k + l + m_used - 1;
        int row;

        for (row = m - 1; row >= 0; --row)
        {
            r[k + l + row] = CL1_IS_POS_INF(f[row]) ? f[row] : r[src--];
        }
    }

#ifndef CL1_NO_RESULT_CHECK
    if (kode == CL1_OPT_SOL_FOUND &&
        !cl1_result_ok(k, l, m, n, A, b, C, d, E, f, layout, x2, r, err))
    {
        kode = CL1_ROUNDING_ERRORS;
    }
#endif

    for (i = 0; i < (size_t)n; ++i)
    {
        x[i] = x2[i];
    }
    if (res != NULL)
    {
        for (i = 0; i < (size_t)klmd; ++i)
        {
            res[i] = r[i];
        }
    }
    if (error != NULL)
    {
        *error = err;
    }
    if (iterations != NULL)
    {
        *iterations = iter;
    }

    return (cl1_result_t)kode;
}

#undef TAB
#undef COST_POS
#undef COST_NEG
#undef ART_POS
#undef ART_NEG
#undef cl1
#undef cl1_extract_solution
#undef cl1_solve
#undef cl1_copy_rows
#undef CL1_IS_POS_INF
#undef cl1_check_rows
#undef cl1_result_ok
