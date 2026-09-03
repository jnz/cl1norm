/**
 * @file test_eigen_interface.cpp
 *
 * Tests for the Eigen C++ interface cl1_double() / cl1_float().
 *
 * Scenarios written with TEST_TYPED() run against both interfaces, the ones
 * written with TEST() are double precision only (they compare against the
 * brute force reference or need the extra accuracy).
 */

#include "test_framework.h"
#include "l1_reference.h"
#include "cl1_typed.h"

#include <Eigen/QR>  /* colPivHouseholderQr, for the least squares comparison */

using Eigen::MatrixXd;
using Eigen::VectorXd;

/* the test problems are set up in double precision and cast to the type
   under test, so that the same numbers feed both interfaces */
template <typename T>
static typename Cl1Solver<T>::Mat to_mat(const MatrixXd& m)
{
    return m.template cast<T>();
}

template <typename T>
static typename Cl1Solver<T>::Vec to_vec(const VectorXd& v)
{
    return v.template cast<T>();
}

template <typename T>
static VectorXd to_double(const typename Cl1Solver<T>::Vec& v)
{
    return v.template cast<double>();
}

/* ------------------------------------------------------------------------ */
/* basic solving                                                             */
/* ------------------------------------------------------------------------ */

/* Square, well conditioned system: the L1 solution is the exact solution. */
TEST_TYPED(eigen_exact_solution)
{
    MatrixXd Ad(3, 3);
    VectorXd Bd(3);

    Ad << 2, 1, -1,
          -3, -1, 2,
          -2, 1, 2;
    Bd << 8, -11, -3;

    const TYPED_MAT A = to_mat<T>(Ad);
    const TYPED_VEC B = to_vec<T>(Bd);
    TYPED_VEC X;

    const cl1_result_t r = Cl1Solver<T>::solve(A, B, X);

    REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);
    REQUIRE_EQ_INT(X.rows(), 3);
    CHECK_NEAR(X(0), 2.0, TYPED_TOL);
    CHECK_NEAR(X(1), 3.0, TYPED_TOL);
    CHECK_NEAR(X(2), -1.0, TYPED_TOL);
    CHECK_NEAR(l1_objective(Ad, Bd, to_double<T>(X)), 0.0, 10.0 * TYPED_TOL);
}

/* Underdetermined system (fewer equations than unknowns): still solvable
   exactly, the residual has to be zero. */
TEST_TYPED(eigen_underdetermined)
{
    MatrixXd Ad(1, 3);
    VectorXd Bd(1);

    Ad << 1, 2, 3;
    Bd << 6;

    const TYPED_MAT A = to_mat<T>(Ad);
    const TYPED_VEC B = to_vec<T>(Bd);
    TYPED_VEC X;

    const cl1_result_t r = Cl1Solver<T>::solve(A, B, X);

    REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);
    REQUIRE_EQ_INT(X.rows(), 3);
    CHECK_NEAR(l1_objective(Ad, Bd, to_double<T>(X)), 0.0, 10.0 * TYPED_TOL);
}

/* A single unknown: median like behaviour of the L1 norm. The minimizer of
   |1-x| + |2-x| + |10-x| is the median, x = 2. */
TEST_TYPED(eigen_single_unknown_is_median)
{
    MatrixXd Ad(3, 1);
    VectorXd Bd(3);

    Ad << 1, 1, 1;
    Bd << 1, 2, 10;

    const TYPED_MAT A = to_mat<T>(Ad);
    const TYPED_VEC B = to_vec<T>(Bd);
    TYPED_VEC X;

    const cl1_result_t r = Cl1Solver<T>::solve(A, B, X);

    REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);
    CHECK_NEAR(X(0), 2.0, TYPED_TOL);
    CHECK_NEAR(l1_objective(Ad, Bd, to_double<T>(X)), 9.0, 10.0 * TYPED_TOL);
}

/* An all zero design matrix leaves x = 0 and the full B as residual. */
TEST_TYPED(eigen_zero_design_matrix)
{
    MatrixXd Ad = MatrixXd::Zero(3, 2);
    VectorXd Bd(3);

    Bd << 1, -2, 3;

    const TYPED_MAT A = to_mat<T>(Ad);
    const TYPED_VEC B = to_vec<T>(Bd);
    TYPED_VEC X;
    TYPED_VEC R;

    const cl1_result_t r = Cl1Solver<T>::solve(A, B, X, NULL, NULL, NULL, NULL,
                                               0, 0, &R);

    REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);
    CHECK_NEAR(X(0), 0.0, TYPED_TOL);
    CHECK_NEAR(X(1), 0.0, TYPED_TOL);
    REQUIRE_EQ_INT(R.rows(), 3);
    CHECK_NEAR(l1_objective(Ad, Bd, to_double<T>(X)), 6.0, 10.0 * TYPED_TOL);
}

/* The whole point of the L1 norm: a single gross outlier must not drag the
   solution away, unlike a least squares fit. */
TEST(eigen_double_outlier_robustness_beats_least_squares)
{
    const int k = 7;
    MatrixXd A(k, 2);
    VectorXd B(k);
    VectorXd X;

    /* y = 1 + 2*t with one broken measurement */
    for (int i = 0; i < k; i++)
    {
        A(i, 0) = 1.0;
        A(i, 1) = (double)i;
        B(i) = 1.0 + 2.0 * (double)i;
    }
    B(3) += 100.0; /* outlier */

    const cl1_result_t r = cl1_double(A, B, X);
    REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);

    /* L1 recovers the true model exactly */
    CHECK_NEAR(X(0), 1.0, 1e-7);
    CHECK_NEAR(X(1), 2.0, 1e-7);

    /* least squares does not */
    const VectorXd Xls = A.colPivHouseholderQr().solve(B);
    CHECK_TRUE((Xls - X).cwiseAbs().maxCoeff() > 1.0);

    /* and the L1 objective of the L1 solution is smaller */
    CHECK_TRUE(l1_objective(A, B, X) <= l1_objective(A, B, Xls) + 1e-9);
}

/* ------------------------------------------------------------------------ */
/* constraints                                                               */
/* ------------------------------------------------------------------------ */

TEST_TYPED(eigen_equality_constraints)
{
    MatrixXd Ad(3, 2);
    VectorXd Bd(3);
    MatrixXd Cd(1, 2);
    VectorXd Dd(1);

    Ad << 1, 0,
          0, 1,
          1, 1;
    Bd << 1, 1, 2;
    Cd << 1, 1;
    Dd << 10;

    const TYPED_MAT A = to_mat<T>(Ad);
    const TYPED_VEC B = to_vec<T>(Bd);
    const TYPED_MAT C = to_mat<T>(Cd);
    const TYPED_VEC D = to_vec<T>(Dd);
    TYPED_VEC X;

    const cl1_result_t r = Cl1Solver<T>::solve(A, B, X, &C, &D);

    REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);

    const VectorXd x = to_double<T>(X);
    CHECK_NEAR((Cd * x - Dd).cwiseAbs().maxCoeff(), 0.0, 10.0 * TYPED_TOL);

    const L1ReferenceResult ref = l1_reference(Ad, Bd, &Cd, &Dd);
    REQUIRE_TRUE(ref.found);
    CHECK_NEAR(l1_objective(Ad, Bd, x), ref.objective, 100.0 * TYPED_TOL);
}

TEST_TYPED(eigen_inequality_constraints)
{
    MatrixXd Ad(4, 2);
    VectorXd Bd(4);
    MatrixXd Ed(2, 2);
    VectorXd Fd(2);

    Ad << 1, 0,
          0, 1,
          1, 1,
          1, -1;
    Bd << 5, 5, 10, 0;
    Ed << 1, 0,
          0, 1;
    Fd << 2, 2;   /* x0 <= 2, x1 <= 2 */

    const TYPED_MAT A = to_mat<T>(Ad);
    const TYPED_VEC B = to_vec<T>(Bd);
    const TYPED_MAT E = to_mat<T>(Ed);
    const TYPED_VEC F = to_vec<T>(Fd);
    TYPED_VEC X;

    const cl1_result_t r = Cl1Solver<T>::solve(A, B, X, NULL, NULL, &E, &F);

    REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);

    const VectorXd x = to_double<T>(X);
    CHECK_LE((Ed * x - Fd).maxCoeff(), 0.0, 10.0 * TYPED_TOL);

    const L1ReferenceResult ref = l1_reference(Ad, Bd, NULL, NULL, &Ed, &Fd);
    REQUIRE_TRUE(ref.found);
    CHECK_NEAR(l1_objective(Ad, Bd, x), ref.objective, 100.0 * TYPED_TOL);
}

TEST_TYPED(eigen_equality_and_inequality_constraints)
{
    MatrixXd Ad(4, 3);
    VectorXd Bd(4);
    MatrixXd Cd(1, 3);
    VectorXd Dd(1);
    MatrixXd Ed(2, 3);
    VectorXd Fd(2);

    Ad << 1, 0, 0,
          0, 1, 0,
          0, 0, 1,
          1, 1, 1;
    Bd << 3, 1, 1, 6;
    Cd << 1, 1, 1;
    Dd << 4;                  /* x0 + x1 + x2 = 4 */
    Ed << 1, 0, 0,
          0, -1, 0;
    Fd << 2, 0;               /* x0 <= 2, x1 >= 0 */

    const TYPED_MAT A = to_mat<T>(Ad);
    const TYPED_VEC B = to_vec<T>(Bd);
    const TYPED_MAT C = to_mat<T>(Cd);
    const TYPED_VEC D = to_vec<T>(Dd);
    const TYPED_MAT E = to_mat<T>(Ed);
    const TYPED_VEC F = to_vec<T>(Fd);
    TYPED_VEC X;
    TYPED_VEC R;

    const cl1_result_t r = Cl1Solver<T>::solve(A, B, X, &C, &D, &E, &F,
                                               0, 0, &R);

    REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);
    REQUIRE_EQ_INT(R.rows(), 4 + 1 + 2);

    const VectorXd x = to_double<T>(X);
    CHECK_NEAR((Cd * x - Dd).cwiseAbs().maxCoeff(), 0.0, 10.0 * TYPED_TOL);
    CHECK_LE((Ed * x - Fd).maxCoeff(), 0.0, 10.0 * TYPED_TOL);

    const L1ReferenceResult ref = l1_reference(Ad, Bd, &Cd, &Dd, &Ed, &Fd);
    REQUIRE_TRUE(ref.found);
    CHECK_NEAR(l1_objective(Ad, Bd, x), ref.objective, 100.0 * TYPED_TOL);
}

/* The residual vector layout is [B - A*x ; D - C*x ; F - E*x]. */
TEST_TYPED(eigen_residual_vector_layout)
{
    MatrixXd Ad(3, 2);
    VectorXd Bd(3);
    MatrixXd Cd(1, 2);
    VectorXd Dd(1);
    MatrixXd Ed(1, 2);
    VectorXd Fd(1);

    Ad << 1, 0,
          0, 1,
          1, 1;
    Bd << 1, 1, 2;
    Cd << 1, -1;
    Dd << 0;
    Ed << 1, 1;
    Fd << 1;

    const TYPED_MAT A = to_mat<T>(Ad);
    const TYPED_VEC B = to_vec<T>(Bd);
    const TYPED_MAT C = to_mat<T>(Cd);
    const TYPED_VEC D = to_vec<T>(Dd);
    const TYPED_MAT E = to_mat<T>(Ed);
    const TYPED_VEC F = to_vec<T>(Fd);
    TYPED_VEC X;
    TYPED_VEC R;

    const cl1_result_t r = Cl1Solver<T>::solve(A, B, X, &C, &D, &E, &F,
                                               0, 0, &R);

    REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);
    REQUIRE_EQ_INT(R.rows(), 5);

    const VectorXd x = to_double<T>(X);
    const VectorXd res_a = Bd - Ad * x;
    const VectorXd res_c = Dd - Cd * x;
    const VectorXd res_e = Fd - Ed * x;

    CHECK_NEAR(R(0), res_a(0), 10.0 * TYPED_TOL);
    CHECK_NEAR(R(1), res_a(1), 10.0 * TYPED_TOL);
    CHECK_NEAR(R(2), res_a(2), 10.0 * TYPED_TOL);
    CHECK_NEAR(R(3), res_c(0), 10.0 * TYPED_TOL); /* equality residual */
    CHECK_NEAR(R(3), 0.0, 10.0 * TYPED_TOL);
    CHECK_NEAR(R(4), res_e(0), 10.0 * TYPED_TOL);
    CHECK_TRUE(R(4) >= -(T)(10.0 * TYPED_TOL));   /* inequality residual */
}

/* Contradictory constraints: x = 1 and x <= 0 has no feasible point. */
TEST_TYPED(eigen_infeasible_constraints)
{
    TYPED_MAT A(1, 1);
    TYPED_VEC B(1);
    TYPED_MAT C(1, 1);
    TYPED_VEC D(1);
    TYPED_MAT E(1, 1);
    TYPED_VEC F(1);
    TYPED_VEC X;

    A << (T)1;
    B << (T)0;
    C << (T)1;
    D << (T)1;    /* x = 1 */
    E << (T)1;
    F << (T)0;    /* x <= 0 */

    CHECK_EQ_INT(Cl1Solver<T>::solve(A, B, X, &C, &D, &E, &F),
                 CL1_NO_SOL_FOUND);
}

/* Passing C without D (or E without F) means "no constraint". */
TEST_TYPED(eigen_constraint_matrix_without_rhs_is_ignored)
{
    TYPED_MAT A(3, 2);
    TYPED_VEC B(3);
    TYPED_MAT C(1, 2);
    TYPED_MAT E(1, 2);
    TYPED_VEC X;
    TYPED_VEC Xref;

    A << (T)1, (T)0,
         (T)0, (T)1,
         (T)1, (T)1;
    B << (T)1, (T)1, (T)2;
    C << (T)1, (T)1;
    E << (T)1, (T)1;

    const cl1_result_t r0 = Cl1Solver<T>::solve(A, B, Xref);
    const cl1_result_t r1 = Cl1Solver<T>::solve(A, B, X, &C, NULL, &E, NULL);

    REQUIRE_EQ_INT(r0, CL1_OPT_SOL_FOUND);
    REQUIRE_EQ_INT(r1, CL1_OPT_SOL_FOUND);
    CHECK_NEAR((X - Xref).cwiseAbs().maxCoeff(), 0.0, 0.0);
}

/* ------------------------------------------------------------------------ */
/* error handling                                                            */
/* ------------------------------------------------------------------------ */

TEST_TYPED(eigen_invalid_dimensions_of_a_and_b)
{
    TYPED_VEC X;

    /* A has no rows */
    {
        TYPED_MAT A(0, 2);
        TYPED_VEC B(0);
        CHECK_EQ_INT(Cl1Solver<T>::solve(A, B, X), CL1_MATRIX_DIM_INVALID);
    }
    /* A has no columns */
    {
        TYPED_MAT A(3, 0);
        TYPED_VEC B(3);
        B << (T)1, (T)2, (T)3;
        CHECK_EQ_INT(Cl1Solver<T>::solve(A, B, X), CL1_MATRIX_DIM_INVALID);
    }
    /* B does not match A */
    {
        TYPED_MAT A(3, 2);
        TYPED_VEC B(2);
        A << (T)1, (T)0, (T)0, (T)1, (T)1, (T)1;
        B << (T)1, (T)2;
        CHECK_EQ_INT(Cl1Solver<T>::solve(A, B, X), CL1_MATRIX_DIM_INVALID);
    }
}

TEST_TYPED(eigen_invalid_dimensions_of_equality_constraints)
{
    TYPED_MAT A(3, 2);
    TYPED_VEC B(3);
    TYPED_VEC X;

    A << (T)1, (T)0, (T)0, (T)1, (T)1, (T)1;
    B << (T)1, (T)1, (T)2;

    /* C and D have a different number of rows */
    {
        TYPED_MAT C(2, 2);
        TYPED_VEC D(1);
        C << (T)1, (T)1, (T)1, (T)-1;
        D << (T)1;
        CHECK_EQ_INT(Cl1Solver<T>::solve(A, B, X, &C, &D),
                     CL1_MATRIX_DIM_INVALID);
    }
    /* C has no rows at all */
    {
        TYPED_MAT C(0, 2);
        TYPED_VEC D(0);
        CHECK_EQ_INT(Cl1Solver<T>::solve(A, B, X, &C, &D),
                     CL1_MATRIX_DIM_INVALID);
    }
    /* C has the wrong number of columns */
    {
        TYPED_MAT C(1, 3);
        TYPED_VEC D(1);
        C << (T)1, (T)1, (T)1;
        D << (T)1;
        CHECK_EQ_INT(Cl1Solver<T>::solve(A, B, X, &C, &D),
                     CL1_MATRIX_DIM_INVALID);
    }
}

TEST_TYPED(eigen_invalid_dimensions_of_inequality_constraints)
{
    TYPED_MAT A(3, 2);
    TYPED_VEC B(3);
    TYPED_VEC X;

    A << (T)1, (T)0, (T)0, (T)1, (T)1, (T)1;
    B << (T)1, (T)1, (T)2;

    /* E and F have a different number of rows */
    {
        TYPED_MAT E(2, 2);
        TYPED_VEC F(1);
        E << (T)1, (T)1, (T)1, (T)-1;
        F << (T)1;
        CHECK_EQ_INT(Cl1Solver<T>::solve(A, B, X, NULL, NULL, &E, &F),
                     CL1_MATRIX_DIM_INVALID);
    }
    /* E has no rows at all */
    {
        TYPED_MAT E(0, 2);
        TYPED_VEC F(0);
        CHECK_EQ_INT(Cl1Solver<T>::solve(A, B, X, NULL, NULL, &E, &F),
                     CL1_MATRIX_DIM_INVALID);
    }
    /* E has the wrong number of columns */
    {
        TYPED_MAT E(1, 3);
        TYPED_VEC F(1);
        E << (T)1, (T)1, (T)1;
        F << (T)1;
        CHECK_EQ_INT(Cl1Solver<T>::solve(A, B, X, NULL, NULL, &E, &F),
                     CL1_MATRIX_DIM_INVALID);
    }
}

/* A too small iteration budget must be reported instead of silently
   returning a half finished solution. */
TEST_TYPED(eigen_max_iterations_reached)
{
    const int k = 12;
    const int n = 5;
    MatrixXd Ad(k, n);
    VectorXd Bd(k);

    TestRandom rng(987654321u);
    for (int i = 0; i < k; i++)
    {
        for (int j = 0; j < n; j++)
        {
            Ad(i, j) = rng.next_double(-3.0, 3.0);
        }
        Bd(i) = rng.next_double(-3.0, 3.0);
    }

    const TYPED_MAT A = to_mat<T>(Ad);
    const TYPED_VEC B = to_vec<T>(Bd);
    TYPED_VEC X;

    CHECK_EQ_INT(Cl1Solver<T>::solve(A, B, X, NULL, NULL, NULL, NULL, 0, 1),
                 CL1_MAX_ITER);

    /* with a generous budget the same problem solves fine */
    CHECK_EQ_INT(Cl1Solver<T>::solve(A, B, X, NULL, NULL, NULL, NULL, 0, 10000),
                 CL1_OPT_SOL_FOUND);
}

/* An explicitly supplied tolerance must be accepted (the default tolerance
   path is covered by all the other tests, which pass 0). */
TEST_TYPED(eigen_explicit_tolerance)
{
    TYPED_MAT A(3, 2);
    TYPED_VEC B(3);
    TYPED_VEC X;

    A << (T)1, (T)0, (T)0, (T)1, (T)1, (T)1;
    B << (T)1, (T)1, (T)2;

    CHECK_EQ_INT(Cl1Solver<T>::solve(A, B, X, NULL, NULL, NULL, NULL,
                                     (T)Cl1Solver<T>::solver_tol()),
                 CL1_OPT_SOL_FOUND);
    CHECK_NEAR(X(0), 1.0, TYPED_TOL);
    CHECK_NEAR(X(1), 1.0, TYPED_TOL);
}

/* ------------------------------------------------------------------------ */
/* randomized cross checks against the brute force reference                 */
/* ------------------------------------------------------------------------ */

TEST(eigen_random_unconstrained_matches_reference)
{
    TestRandom rng(20240815u);

    for (int trial = 0; trial < 40; trial++)
    {
        const int n = rng.next_int(1, 3);
        const int k = n + rng.next_int(1, 4);

        MatrixXd A(k, n);
        VectorXd B(k);
        VectorXd X;

        for (int i = 0; i < k; i++)
        {
            for (int j = 0; j < n; j++)
            {
                A(i, j) = rng.next_double(-2.0, 2.0);
            }
            B(i) = rng.next_double(-2.0, 2.0);
        }

        if (A.fullPivLu().rank() < n)
        {
            continue; /* the reference needs a full column rank A */
        }

        const cl1_result_t r = cl1_double(A, B, X);
        REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);

        const L1ReferenceResult ref = l1_reference(A, B);
        REQUIRE_TRUE(ref.found);

        CHECK_NEAR(l1_objective(A, B, X), ref.objective, 1e-6);
    }
}

TEST(eigen_random_equality_constrained_matches_reference)
{
    TestRandom rng(11223344u);

    for (int trial = 0; trial < 25; trial++)
    {
        const int n = rng.next_int(2, 3);
        const int k = n + rng.next_int(1, 3);
        const int l = 1;

        MatrixXd A(k, n);
        VectorXd B(k);
        MatrixXd C(l, n);
        VectorXd D(l);
        VectorXd X;

        for (int i = 0; i < k; i++)
        {
            for (int j = 0; j < n; j++)
            {
                A(i, j) = rng.next_double(-2.0, 2.0);
            }
            B(i) = rng.next_double(-2.0, 2.0);
        }
        for (int j = 0; j < n; j++)
        {
            C(0, j) = rng.next_double(-2.0, 2.0);
        }
        D(0) = rng.next_double(-2.0, 2.0);

        if (A.fullPivLu().rank() < n || C.cwiseAbs().maxCoeff() < 0.1)
        {
            continue;
        }

        const cl1_result_t r = cl1_double(A, B, X, &C, &D);
        REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);
        CHECK_NEAR((C * X - D).cwiseAbs().maxCoeff(), 0.0, 1e-7);

        const L1ReferenceResult ref = l1_reference(A, B, &C, &D);
        REQUIRE_TRUE(ref.found);
        CHECK_NEAR(l1_objective(A, B, X), ref.objective, 1e-6);
    }
}

TEST(eigen_random_inequality_constrained_matches_reference)
{
    TestRandom rng(55667788u);

    for (int trial = 0; trial < 25; trial++)
    {
        const int n = rng.next_int(2, 3);
        const int k = n + rng.next_int(1, 3);
        const int m = rng.next_int(1, 2);

        MatrixXd A(k, n);
        VectorXd B(k);
        MatrixXd E(m, n);
        VectorXd F(m);
        VectorXd X;

        for (int i = 0; i < k; i++)
        {
            for (int j = 0; j < n; j++)
            {
                A(i, j) = rng.next_double(-2.0, 2.0);
            }
            B(i) = rng.next_double(-2.0, 2.0);
        }

        /* build the inequalities around a random interior point so that the
           feasible set is guaranteed to be non empty */
        VectorXd x0(n);
        for (int j = 0; j < n; j++)
        {
            x0(j) = rng.next_double(-1.0, 1.0);
        }
        for (int i = 0; i < m; i++)
        {
            for (int j = 0; j < n; j++)
            {
                E(i, j) = rng.next_double(-2.0, 2.0);
            }
        }
        F = E * x0 + VectorXd::Constant(m, 0.25);

        if (A.fullPivLu().rank() < n)
        {
            continue;
        }

        const cl1_result_t r = cl1_double(A, B, X, NULL, NULL, &E, &F);
        REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);
        CHECK_LE((E * X - F).maxCoeff(), 0.0, 1e-7);

        const L1ReferenceResult ref = l1_reference(A, B, NULL, NULL, &E, &F);
        REQUIRE_TRUE(ref.found);
        CHECK_NEAR(l1_objective(A, B, X), ref.objective, 1e-6);
    }
}

/* ------------------------------------------------------------------------ */
/* larger problems: optimality is checked without a brute force reference    */
/* ------------------------------------------------------------------------ */

/* For a convex objective a local optimum is a global one: no small
   perturbation of the returned solution may decrease the L1 objective.
   Additionally an L1 optimum interpolates at least n of the observations. */
TEST(eigen_large_problem_is_locally_optimal)
{
    const int k = 40;
    const int n = 5;

    MatrixXd A(k, n);
    VectorXd B(k);
    VectorXd X;

    TestRandom rng(31415926u);
    VectorXd truth(n);
    for (int j = 0; j < n; j++)
    {
        truth(j) = rng.next_double(-2.0, 2.0);
    }
    for (int i = 0; i < k; i++)
    {
        for (int j = 0; j < n; j++)
        {
            A(i, j) = rng.next_double(-1.0, 1.0);
        }
        B(i) = A.row(i) * truth;
        if ((i % 7) == 0)
        {
            B(i) += rng.next_double(-10.0, 10.0); /* sparse gross errors */
        }
    }

    const cl1_result_t r = cl1_double(A, B, X);
    REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);

    const double obj = l1_objective(A, B, X);

    /* at least n residuals are (numerically) zero at an L1 vertex solution */
    int zero_residuals = 0;
    const VectorXd res = B - A * X;
    for (int i = 0; i < k; i++)
    {
        if (fabs(res(i)) < 1e-8)
        {
            zero_residuals++;
        }
    }
    CHECK_TRUE(zero_residuals >= n);

    /* no descent direction */
    for (int trial = 0; trial < 200; trial++)
    {
        VectorXd dir(n);
        for (int j = 0; j < n; j++)
        {
            dir(j) = rng.next_double(-1.0, 1.0);
        }
        const double norm = dir.norm();
        if (norm < 1e-6)
        {
            continue;
        }
        dir /= norm;

        static const double steps[4] = { 1e-6, 1e-4, 1e-2, 1e-1 };
        for (int si = 0; si < 4; si++)
        {
            const VectorXd xp = X + steps[si] * dir;
            CHECK_TRUE(l1_objective(A, B, xp) >= obj - 1e-9);
        }
    }
}

/* Same idea, but with active inequality constraints in the mix. */
TEST(eigen_large_constrained_problem_is_feasible_and_optimal)
{
    const int k = 30;
    const int n = 4;
    const int l = 1;
    const int m = 3;

    MatrixXd A(k, n);
    VectorXd B(k);
    MatrixXd C(l, n);
    VectorXd D(l);
    MatrixXd E(m, n);
    VectorXd F(m);
    VectorXd X;
    VectorXd R;

    TestRandom rng(27182818u);
    VectorXd x0(n);
    for (int j = 0; j < n; j++)
    {
        x0(j) = rng.next_double(-1.0, 1.0);
    }
    for (int i = 0; i < k; i++)
    {
        for (int j = 0; j < n; j++)
        {
            A(i, j) = rng.next_double(-1.0, 1.0);
        }
        B(i) = rng.next_double(-2.0, 2.0);
    }
    for (int j = 0; j < n; j++)
    {
        C(0, j) = rng.next_double(-1.0, 1.0);
    }
    D = C * x0;
    for (int i = 0; i < m; i++)
    {
        for (int j = 0; j < n; j++)
        {
            E(i, j) = rng.next_double(-1.0, 1.0);
        }
    }
    F = E * x0 + VectorXd::Constant(m, 0.1);

    const cl1_result_t r = cl1_double(A, B, X, &C, &D, &E, &F, 0, 0, &R);
    REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);
    REQUIRE_EQ_INT(R.rows(), k + l + m);

    CHECK_NEAR((C * X - D).cwiseAbs().maxCoeff(), 0.0, 1e-7);
    CHECK_LE((E * X - F).maxCoeff(), 0.0, 1e-7);

    /* the starting point x0 is feasible, so it cannot be better */
    CHECK_TRUE(l1_objective(A, B, X) <= l1_objective(A, B, x0) + 1e-7);

    /* no feasible descent direction */
    const double obj = l1_objective(A, B, X);
    for (int trial = 0; trial < 200; trial++)
    {
        VectorXd dir(n);
        for (int j = 0; j < n; j++)
        {
            dir(j) = rng.next_double(-1.0, 1.0);
        }
        const double norm = dir.norm();
        if (norm < 1e-6)
        {
            continue;
        }
        dir /= norm;

        static const double steps[3] = { 1e-6, 1e-3, 1e-1 };
        for (int si = 0; si < 3; si++)
        {
            const VectorXd xp = X + steps[si] * dir;
            if (!l1_reference_feasible(xp, &C, &D, &E, &F, 1e-9))
            {
                continue;
            }
            CHECK_TRUE(l1_objective(A, B, xp) >= obj - 1e-9);
        }
    }
}

/* Repeated calls must not depend on each other (no hidden global state). */
TEST(eigen_repeated_calls_are_deterministic)
{
    MatrixXd A(5, 2);
    VectorXd B(5);
    VectorXd X1;
    VectorXd X2;

    A << 1, 0,
         0, 1,
         1, 1,
         1, 2,
         2, 1;
    B << 1, 2, 3, 5, 4;

    const cl1_result_t r1 = cl1_double(A, B, X1);

    MatrixXd other(2, 2);
    VectorXd otherb(2);
    VectorXd otherx;
    other << 3, 1, 1, 3;
    otherb << 1, 1;
    cl1_double(other, otherb, otherx);

    const cl1_result_t r2 = cl1_double(A, B, X2);

    CHECK_EQ_INT(r1, r2);
    REQUIRE_EQ_INT(X1.rows(), X2.rows());
    CHECK_NEAR((X1 - X2).cwiseAbs().maxCoeff(), 0.0, 0.0);
}
