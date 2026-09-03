/**
 * @file test_c_interface.cpp
 *
 * Tests for the plain C entry points cl1_c_double() and cl1_c_float().
 * These exercise the raw Fortran style interface (q matrix, workspace arrays,
 * kode flag) without going through the Eigen convenience wrapper.
 *
 * Every scenario is written once with TEST_TYPED() and run against both the
 * float and the double instantiation of the solver.
 */

#include "test_framework.h"
#include "l1_reference.h"
#include "cl1_typed.h"

#include <vector>

/* ------------------------------------------------------------------------ */
/* helpers                                                                   */
/* ------------------------------------------------------------------------ */

/**
 * Helper that allocates all workspace arrays required by the cl1_c_*()
 * functions and fills the q matrix row by row.
 */
template <typename T>
struct Cl1RawProblem
{
    int k, l, m, n;
    int klmd, klm2d, nklmd, n2d;

    std::vector<T>   q;
    std::vector<T>   x;
    std::vector<T>   res;
    std::vector<T>   cu;
    std::vector<int> iu;
    std::vector<int> s;

    int kode;
    int iter;
    T   toler;
    T   error;

    Cl1RawProblem(int k_, int l_, int m_, int n_)
        : k(k_), l(l_), m(m_), n(n_)
    {
        klmd  = k + l + m;
        klm2d = k + l + m + 2;
        nklmd = n + k + l + m + 2;
        n2d   = n + 2;

        q.assign((size_t)klm2d * (size_t)n2d, (T)0);
        x.assign((size_t)n2d, (T)0);
        res.assign((size_t)klmd, (T)0);
        cu.assign((size_t)2 * (size_t)nklmd, (T)0);
        iu.assign((size_t)2 * (size_t)nklmd, 0);
        s.assign((size_t)klmd, 0);

        kode  = 0;
        iter  = 10 * klmd;
        toler = (T)Cl1Solver<T>::solver_tol();
        error = (T)0;
    }

    /* row: 0-based row index into the stacked [A B; C D; E F] matrix */
    void set_row(int row, const double* coeff, double rhs)
    {
        int j;
        for (j = 0; j < n; j++)
        {
            q[(size_t)row + (size_t)j * (size_t)klm2d] = (T)coeff[j];
        }
        q[(size_t)row + (size_t)n * (size_t)klm2d] = (T)rhs;
    }

    void solve(void)
    {
        /* iter is in/out: an upper bound on entry, the number of iterations
           actually used on exit */
        const int budget = iter;

        Cl1Solver<T>::cl1_c(k, l, m, n, klmd, klm2d, nklmd, n2d,
                            &q[0], &kode, toler, &iter, &x[0], &res[0],
                            &error, &cu[0], &iu[0], &s[0]);

        /* checked in every scenario, not just in the ones that run out of
           iterations: overrunning the budget is a contract violation even
           when the returned solution happens to be correct */
        if (iter > budget)
        {
            test_fail(__FILE__, __LINE__,
                      "iteration budget exceeded: allowed %i, used %i",
                      budget, iter);
        }
        if (iter < 0)
        {
            test_fail(__FILE__, __LINE__, "negative iteration count %i", iter);
        }
    }
};

/* ------------------------------------------------------------------------ */
/* tests                                                                     */
/* ------------------------------------------------------------------------ */

/* A well determined 2x2 system has an exact solution with zero residual. */
TEST_TYPED(c_exact_2x2)
{
    Cl1RawProblem<T> p(2, 0, 0, 2);

    const double r0[2] = { 1.0, 1.0 };
    const double r1[2] = { 1.0, -1.0 };

    p.set_row(0, r0, 3.0);   /*  x0 + x1 = 3 */
    p.set_row(1, r1, 1.0);   /*  x0 - x1 = 1 */

    p.solve();

    CHECK_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_NEAR(p.x[0], 2.0, TYPED_TOL);
    CHECK_NEAR(p.x[1], 1.0, TYPED_TOL);
    CHECK_NEAR(p.error, 0.0, TYPED_TOL);
    CHECK_NEAR(p.res[0], 0.0, TYPED_TOL);
    CHECK_NEAR(p.res[1], 0.0, TYPED_TOL);
    CHECK_TRUE(p.iter >= 1);
}

/* Overdetermined fit with a gross outlier: the L1 solution must interpolate
   the clean points and leave the outlier as a large residual. The optimum is
   cross checked against the brute force reference. */
TEST_TYPED(c_overdetermined_with_outlier)
{
    const int k = 5;
    const int n = 2;
    Cl1RawProblem<T> p(k, 0, 0, n);

    /* y = 2 + 3*t, one grossly wrong measurement at t = 2 */
    const double t[5] = { 0.0, 1.0, 2.0, 3.0, 4.0 };
    const double y[5] = { 2.0, 5.0, 50.0, 11.0, 14.0 };

    Eigen::MatrixXd A(k, n);
    Eigen::VectorXd B(k);

    for (int i = 0; i < k; i++)
    {
        const double row[2] = { 1.0, t[i] };
        p.set_row(i, row, y[i]);
        A(i, 0) = 1.0;
        A(i, 1) = t[i];
        B(i) = y[i];
    }

    p.solve();

    const L1ReferenceResult ref = l1_reference(A, B);
    REQUIRE_TRUE(ref.found);

    CHECK_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_NEAR(p.error, ref.objective, 100.0 * TYPED_TOL);
    CHECK_NEAR(p.x[0], 2.0, 100.0 * TYPED_TOL);
    CHECK_NEAR(p.x[1], 3.0, 100.0 * TYPED_TOL);
    /* the outlier shows up as a large residual, everything else fits */
    CHECK_NEAR(p.res[2], 42.0, 1000.0 * TYPED_TOL); /* B - A*X = 50 - 8 */
    CHECK_NEAR(p.res[0], 0.0, 100.0 * TYPED_TOL);
    CHECK_NEAR(p.res[4], 0.0, 100.0 * TYPED_TOL);
}

/* kode = 1: implicit non negativity constraint on the unknown x >= 0.
   The unconstrained L1 solution would be x = -5. */
TEST_TYPED(c_kode1_x_restricted_nonnegative)
{
    Cl1RawProblem<T> p(1, 0, 0, 1);

    const double r0[1] = { 1.0 };
    p.set_row(0, r0, -5.0);

    p.kode = 1;
    p.x[0] = (T)1.0; /* x >= 0 */

    p.solve();

    CHECK_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_NEAR(p.x[0], 0.0, TYPED_TOL);
    CHECK_NEAR(p.error, 5.0, TYPED_TOL);
}

/* kode = 1: implicit non positivity constraint on the unknown x <= 0. */
TEST_TYPED(c_kode1_x_restricted_nonpositive)
{
    Cl1RawProblem<T> p(1, 0, 0, 1);

    const double r0[1] = { 1.0 };
    p.set_row(0, r0, 5.0);

    p.kode = 1;
    p.x[0] = (T)-1.0; /* x <= 0 */

    p.solve();

    CHECK_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_NEAR(p.x[0], 0.0, TYPED_TOL);
    CHECK_NEAR(p.error, 5.0, TYPED_TOL);
}

/* kode = 1 with several unknowns of mixed sign restrictions. */
TEST_TYPED(c_kode1_mixed_x_restrictions)
{
    Cl1RawProblem<T> p(3, 0, 0, 3);

    const double e0[3] = { 1.0, 0.0, 0.0 };
    const double e1[3] = { 0.0, 1.0, 0.0 };
    const double e2[3] = { 0.0, 0.0, 1.0 };

    p.set_row(0, e0, -4.0);
    p.set_row(1, e1, 7.0);
    p.set_row(2, e2, -2.0);

    p.kode = 1;
    p.x[0] = (T)1.0;   /* x0 >= 0, wants -4 */
    p.x[1] = (T)-1.0;  /* x1 <= 0, wants  7 */
    p.x[2] = (T)0.0;   /* x2 unrestricted    */

    p.solve();

    CHECK_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_NEAR(p.x[0], 0.0, TYPED_TOL);
    CHECK_NEAR(p.x[1], 0.0, TYPED_TOL);
    CHECK_NEAR(p.x[2], -2.0, TYPED_TOL);
    CHECK_NEAR(p.error, 11.0, 10.0 * TYPED_TOL); /* 4 + 7 + 0 */
}

/* kode = 1: sign restriction on the residuals b - A*x >= 0, i.e. x <= 0 here.
   min |0 - x| + |2 - x| for x <= 0 is attained at x = 0 with value 2. */
TEST_TYPED(c_kode1_residual_restricted_nonnegative)
{
    Cl1RawProblem<T> p(2, 0, 0, 1);

    const double r0[1] = { 1.0 };
    p.set_row(0, r0, 0.0);
    p.set_row(1, r0, 2.0);

    p.kode   = 1;
    p.x[0]   = (T)0.0;  /* x unrestricted */
    p.res[0] = (T)1.0;  /* residual 0 >= 0 */
    p.res[1] = (T)1.0;  /* residual 1 >= 0 */

    p.solve();

    CHECK_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_NEAR(p.x[0], 0.0, TYPED_TOL);
    CHECK_NEAR(p.error, 2.0, TYPED_TOL);
    CHECK_TRUE(p.res[0] >= -(T)TYPED_TOL);
    CHECK_TRUE(p.res[1] >= -(T)TYPED_TOL);
}

/* kode = 1 with residuals restricted to be <= 0, i.e. A*x >= b.
   min |-1 - x| + |1 - x| for x >= 1 is attained at x = 1 with value 2. */
TEST_TYPED(c_kode1_residual_restricted_nonpositive)
{
    Cl1RawProblem<T> p(2, 0, 0, 1);

    const double r0[1] = { 1.0 };
    p.set_row(0, r0, -1.0);
    p.set_row(1, r0, 1.0);

    p.kode   = 1;
    p.x[0]   = (T)0.0;
    p.res[0] = (T)-1.0; /* residual 0 <= 0 */
    p.res[1] = (T)-1.0; /* residual 1 <= 0 */

    p.solve();

    CHECK_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_NEAR(p.x[0], 1.0, TYPED_TOL);
    CHECK_NEAR(p.error, 2.0, 10.0 * TYPED_TOL);
    CHECK_TRUE(p.res[0] <= (T)TYPED_TOL);
    CHECK_TRUE(p.res[1] <= (T)TYPED_TOL);
}

/* Residual sign restrictions that are violated by the starting tableau force
   the solver through phase 1 (both signs of the right hand side). */
TEST_TYPED(c_kode1_residual_restrictions_force_phase1)
{
    Cl1RawProblem<T> p(4, 0, 0, 2);

    const double a0[2] = { 1.0, 0.0 };
    const double a1[2] = { 0.0, 1.0 };
    const double a2[2] = { 1.0, 1.0 };
    const double a3[2] = { 1.0, -1.0 };

    p.set_row(0, a0, 3.0);   /* positive rhs, residual forced <= 0 */
    p.set_row(1, a1, -3.0);  /* negative rhs, residual forced >= 0 */
    p.set_row(2, a2, 1.0);
    p.set_row(3, a3, 1.0);

    p.kode   = 1;
    p.x[0]   = (T)0.0;
    p.x[1]   = (T)0.0;
    p.res[0] = (T)-1.0; /* b0 - a0*x <= 0  =>  x0 >= 3  */
    p.res[1] = (T)1.0;  /* b1 - a1*x >= 0  =>  x1 <= -3 */
    p.res[2] = (T)0.0;
    p.res[3] = (T)0.0;

    p.solve();

    REQUIRE_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_TRUE(p.x[0] >= (T)3.0 - (T)(10.0 * TYPED_TOL));
    CHECK_TRUE(p.x[1] <= (T)-3.0 + (T)(10.0 * TYPED_TOL));
    CHECK_TRUE(p.res[0] <= (T)(10.0 * TYPED_TOL));
    CHECK_TRUE(p.res[1] >= -(T)(10.0 * TYPED_TOL));
}

/* Equality constraint through the raw C interface (l = 1). */
TEST_TYPED(c_equality_constraint)
{
    const int k = 3;
    const int l = 1;
    const int n = 2;
    Cl1RawProblem<T> p(k, l, 0, n);

    const double a0[2] = { 1.0, 0.0 };
    const double a1[2] = { 0.0, 1.0 };
    const double a2[2] = { 1.0, 1.0 };
    const double c0[2] = { 1.0, 1.0 };

    p.set_row(0, a0, 1.0);
    p.set_row(1, a1, 1.0);
    p.set_row(2, a2, 2.0);
    p.set_row(3, c0, 10.0); /* x0 + x1 = 10 */

    p.solve();

    CHECK_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_NEAR((double)p.x[0] + (double)p.x[1], 10.0, 10.0 * TYPED_TOL);
    /* residual of the equality constraint must be zero */
    CHECK_NEAR(p.res[k], 0.0, 10.0 * TYPED_TOL);

    Eigen::MatrixXd A(k, n);
    Eigen::VectorXd B(k);
    A << 1, 0, 0, 1, 1, 1;
    B << 1, 1, 2;
    Eigen::MatrixXd C(l, n);
    Eigen::VectorXd D(l);
    C << 1, 1;
    D << 10;

    const L1ReferenceResult ref = l1_reference(A, B, &C, &D);
    REQUIRE_TRUE(ref.found);
    CHECK_NEAR(p.error, ref.objective, 100.0 * TYPED_TOL);
}

/* Linearly dependent (but consistent) equality constraints: the solver has to
   deal with a redundant row during phase 1. */
TEST_TYPED(c_redundant_equality_constraints)
{
    const int k = 3;
    const int l = 2;
    const int n = 2;
    Cl1RawProblem<T> p(k, l, 0, n);

    const double a0[2] = { 1.0, 0.0 };
    const double a1[2] = { 0.0, 1.0 };
    const double a2[2] = { 1.0, 1.0 };
    const double c0[2] = { 1.0, 1.0 };
    const double c1[2] = { 2.0, 2.0 };

    p.set_row(0, a0, 1.0);
    p.set_row(1, a1, 1.0);
    p.set_row(2, a2, 2.0);
    p.set_row(3, c0, 4.0);  /*   x0 +   x1 = 4 */
    p.set_row(4, c1, 8.0);  /* 2*x0 + 2*x1 = 8 (same constraint) */

    p.solve();

    REQUIRE_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_NEAR((double)p.x[0] + (double)p.x[1], 4.0, 10.0 * TYPED_TOL);
}

/* Inequality constraint through the raw C interface (m = 1). */
TEST_TYPED(c_inequality_constraint)
{
    const int k = 2;
    const int m = 1;
    const int n = 1;
    Cl1RawProblem<T> p(k, 0, m, n);

    const double one[1] = { 1.0 };

    p.set_row(0, one, 4.0);  /* x = 4 */
    p.set_row(1, one, 6.0);  /* x = 6 */
    p.set_row(2, one, 2.0);  /* x <= 2 */

    p.solve();

    CHECK_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_LE(p.x[0], 2.0, TYPED_TOL);
    CHECK_NEAR(p.x[0], 2.0, 10.0 * TYPED_TOL);
    CHECK_NEAR(p.error, 6.0, 100.0 * TYPED_TOL); /* |4-2| + |6-2| */
    /* residual of the inequality row is f - E*x >= 0 */
    CHECK_TRUE(p.res[k] >= -(T)(10.0 * TYPED_TOL));
}

/* An inequality with a negative right hand side is not satisfied by x = 0,
   so the solver has to run a phase 1 to become feasible. */
TEST_TYPED(c_inequality_requires_phase1)
{
    const int k = 2;
    const int m = 1;
    const int n = 1;
    Cl1RawProblem<T> p(k, 0, m, n);

    const double one[1]   = { 1.0 };
    const double minus[1] = { -1.0 };

    p.set_row(0, one, 0.0);    /* x = 0 */
    p.set_row(1, one, 1.0);    /* x = 1 */
    p.set_row(2, minus, -5.0); /* -x <= -5  =>  x >= 5 */

    p.solve();

    REQUIRE_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_NEAR(p.x[0], 5.0, 10.0 * TYPED_TOL);
    CHECK_NEAR(p.error, 9.0, 100.0 * TYPED_TOL); /* |0-5| + |1-5| */
}

/* A negative right hand side triggers the internal row negation branch. */
TEST_TYPED(c_negative_rhs)
{
    Cl1RawProblem<T> p(2, 0, 0, 2);

    const double r0[2] = { 1.0, 1.0 };
    const double r1[2] = { 1.0, -1.0 };

    p.set_row(0, r0, -3.0);
    p.set_row(1, r1, -1.0);

    p.solve();

    CHECK_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_NEAR(p.x[0], -2.0, TYPED_TOL);
    CHECK_NEAR(p.x[1], -1.0, TYPED_TOL);
    CHECK_NEAR(p.error, 0.0, TYPED_TOL);
}

/* Only one iteration allowed: the solver has to bail out with CL1_MAX_ITER. */
TEST_TYPED(c_max_iterations_reached)
{
    const int k = 8;
    const int n = 4;
    Cl1RawProblem<T> p(k, 0, 0, n);

    TestRandom rng(4711u);
    for (int i = 0; i < k; i++)
    {
        double row[4];
        for (int j = 0; j < n; j++)
        {
            row[j] = rng.next_double(-5.0, 5.0);
        }
        p.set_row(i, row, rng.next_double(-5.0, 5.0));
    }

    p.iter = 1;
    p.solve();

    CHECK_EQ_INT(p.kode, CL1_MAX_ITER);
}

/* Contradictory equality/inequality constraints have no feasible point. */
TEST_TYPED(c_infeasible_constraints)
{
    const int k = 1;
    const int l = 1;
    const int m = 1;
    const int n = 1;
    Cl1RawProblem<T> p(k, l, m, n);

    const double one[1] = { 1.0 };

    p.set_row(0, one, 0.0);  /* x = 0 (objective) */
    p.set_row(1, one, 1.0);  /* x = 1 (equality)  */
    p.set_row(2, one, 0.0);  /* x <= 0            */

    p.solve();

    CHECK_EQ_INT(p.kode, CL1_NO_SOL_FOUND);
}

/* As many independent equality constraints as unknowns: the constraints
   alone determine the solution and the simplex consumes every column. */
TEST_TYPED(c_equality_constraints_determine_solution)
{
    const int k = 2;
    const int l = 2;
    const int n = 2;
    Cl1RawProblem<T> p(k, l, 0, n);

    const double a0[2] = { 1.0, 0.0 };
    const double a1[2] = { 0.0, 1.0 };
    const double c0[2] = { 1.0, 1.0 };
    const double c1[2] = { 1.0, -1.0 };

    p.set_row(0, a0, 0.0);
    p.set_row(1, a1, 0.0);
    p.set_row(2, c0, 2.0);   /* x0 + x1 = 2 */
    p.set_row(3, c1, 0.0);   /* x0 - x1 = 0 */

    p.solve();

    REQUIRE_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_NEAR(p.x[0], 1.0, 10.0 * TYPED_TOL);
    CHECK_NEAR(p.x[1], 1.0, 10.0 * TYPED_TOL);
    CHECK_NEAR(p.error, 2.0, 100.0 * TYPED_TOL);
}

/* A larger kode = 1 problem: several restricted unknowns, more observations
   than unknowns and an outlier, so the simplex has to pivot repeatedly while
   honouring the sign restrictions. */
TEST_TYPED(c_kode1_larger_restricted_problem)
{
    const int k = 6;
    const int n = 3;
    Cl1RawProblem<T> p(k, 0, 0, n);

    static const double rows[6][3] = {
        {  1.0,  0.0,  0.0 },
        {  0.0,  1.0,  0.0 },
        {  0.0,  0.0,  1.0 },
        {  1.0,  1.0,  1.0 },
        {  1.0, -1.0,  2.0 },
        {  2.0,  1.0, -1.0 }
    };
    static const double rhs[6] = { -3.0, 4.0, 1.0, 2.0, -8.0, 20.0 };

    for (int i = 0; i < k; i++)
    {
        p.set_row(i, rows[i], rhs[i]);
    }

    p.kode = 1;
    p.x[0] = (T)1.0;   /* x0 >= 0 */
    p.x[1] = (T)-1.0;  /* x1 <= 0 */
    p.x[2] = (T)0.0;   /* x2 unrestricted */

    p.solve();

    REQUIRE_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);
    CHECK_TRUE(p.x[0] >= -(T)(10.0 * TYPED_TOL));
    CHECK_TRUE(p.x[1] <= (T)(10.0 * TYPED_TOL));

    /* the reported error must match the residuals that come back */
    double sum = 0.0;
    for (int i = 0; i < k; i++)
    {
        sum += fabs((double)p.res[i]);
    }
    CHECK_NEAR(p.error, sum, 1000.0 * TYPED_TOL);
}

/* ------------------------------------------------------------------------ */
/* published reference case                                                  */
/* ------------------------------------------------------------------------ */

/**
 * Example 2 of the original publication:
 *
 *   I. Barrodale and F. D. K. Roberts, Algorithm 552, ACM TOMS 6, 2 (1980),
 *   page 233, https://doi.org/10.1145/355887.355896
 *
 * The authors devised it "to demonstrate the ability of our algorithm to
 * handle rank deficient problems": the 8x5 matrix A has rank 3 and the 3x5
 * matrix C has rank 2, "which causes one artificial vector to remain in the
 * basis at the end of phase 1".
 *
 * Their published result is ERROR = 26.148 in 3 iterations. This is the only
 * check in the suite whose expected value comes from the authors rather than
 * from our own reference solver, so it validates the whole chain: the
 * original FORTRAN, the f2c translation, and the restructured C code.
 */
TEST_TYPED(c_paper_example2_rank_deficient)
{
    const int k = 8;
    const int l = 3;
    const int m = 2;
    const int n = 5;

    Cl1RawProblem<T> p(k, l, m, n);

    static const double A[8][5] = {
        { 2, 0, 1,  3,  1 },
        { 7, 4, 4, 15,  7 },
        { 9, 4, 7, 20,  6 },
        { 2, 2, 1,  5,  3 },
        { 9, 3, 2, 14, 10 },
        { 4, 5, 0,  9,  9 },
        { 4, 4, 9, 17, -1 },
        { 1, 6, 2,  9,  5 }
    };
    static const double b[8] = { 7, 4, 7, 4, 0, 4, 9, 6 };

    static const double C[3][5] = {
        { 0, 4,  5,  9, -1 },
        { 3, 2,  7, 12, -2 },
        { 3, 6, 12, 21, -3 }
    };
    static const double d[3] = { 5, 1, 6 };

    static const double E[2][5] = {
        { 0, 3, 6,  9, -3 },
        { 6, 2, 4, 12,  4 }
    };
    static const double f[2] = { 5, 6 };

    int i;

    for (i = 0; i < k; i++)
    {
        p.set_row(i, A[i], b[i]);
    }
    for (i = 0; i < l; i++)
    {
        p.set_row(k + i, C[i], d[i]);
    }
    for (i = 0; i < m; i++)
    {
        p.set_row(k + l + i, E[i], f[i]);
    }

    p.solve();

    REQUIRE_EQ_INT(p.kode, CL1_OPT_SOL_FOUND);

    /* the published value, given to five significant digits */
    CHECK_NEAR(p.error, 26.148, 5e-3);
    CHECK_EQ_INT(p.iter, 3);

    /* and the solution really is feasible */
    for (i = 0; i < l; i++)
    {
        double cx = 0.0;
        int j;
        for (j = 0; j < n; j++)
        {
            cx += C[i][j] * (double)p.x[j];
        }
        CHECK_NEAR(cx, d[i], 1000.0 * TYPED_TOL);
    }
    for (i = 0; i < m; i++)
    {
        double ex = 0.0;
        int j;
        for (j = 0; j < n; j++)
        {
            ex += E[i][j] * (double)p.x[j];
        }
        CHECK_LE(ex, f[i], 1000.0 * TYPED_TOL);
    }
}
