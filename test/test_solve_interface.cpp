/**
 * @file test_solve_interface.cpp
 *
 * Tests for the convenience C interface cl1_solve_double() / cl1_solve_float().
 *
 * cl1_solve_*() adds no numerics of its own: it packs A, b, C, d, E, f into
 * the Q tableau inside the caller's workspace and runs the low level solver.
 * So the central test is a differential one -- on a randomized corpus the
 * result must be bit identical to cl1_c_*() on a hand packed Q. Everything
 * else covers what the wrapper adds: the row-major layout, const inputs,
 * optional outputs, defaults, workspace sizing and argument checks.
 */

#include "test_framework.h"
#include "l1_reference.h"
#include "cl1_typed.h"

#include <limits.h>
#include <math.h>
#include <string.h>
#include <limits>
#include <vector>

/* ------------------------------------------------------------------------ */
/* helpers                                                                   */
/* ------------------------------------------------------------------------ */

/**
 * A problem with separate, column-major A, b, C, d, E, f, plus everything
 * needed to call cl1_solve_*() on it.
 */
template <typename T>
struct SolveProblem
{
    int k, l, m, n;
    std::vector<T> A, b, C, d, E, f;   /* column-major */

    std::vector<T>   x, res, work;
    std::vector<int> iwork;
    T   error;
    int iterations;

    SolveProblem(int k_, int l_, int m_, int n_)
        : k(k_), l(l_), m(m_), n(n_),
          A((size_t)(k_ * n_)), b((size_t)k_),
          C((size_t)(l_ * n_)), d((size_t)l_),
          E((size_t)(m_ * n_)), f((size_t)m_),
          x((size_t)n_), res((size_t)(k_ + l_ + m_)),
          work(CL1_WORK_LEN(k_, l_, m_, n_)),
          iwork(CL1_IWORK_LEN(k_, l_, m_, n_)),
          error(0), iterations(0)
    {
    }

    /* fills everything with random data; with `integers` the values are
       small integers, which provokes exact ties and degenerate vertices */
    void randomize(TestRandom& rng, bool integers)
    {
        fill(rng, A, integers);
        fill(rng, b, integers);
        fill(rng, C, integers);
        fill(rng, d, integers);
        fill(rng, E, integers);
        fill(rng, f, integers);
    }

    static void fill(TestRandom& rng, std::vector<T>& v, bool integers)
    {
        size_t i;
        for (i = 0; i < v.size(); ++i)
        {
            v[i] = integers ? (T)rng.next_int(-3, 3)
                            : (T)rng.next_double(-10.0, 10.0);
        }
    }

    static const T* ptr(const std::vector<T>& v)
    {
        return v.empty() ? NULL : &v[0];
    }

    cl1_result_t solve(cl1_layout_t layout = CL1_COL_MAJOR,
                       T tolerance = (T)Cl1Solver<T>::solver_tol(),
                       int max_iter = 0)
    {
        return Cl1Solver<T>::solve_c(k, l, m, n,
                                     ptr(A), ptr(b), ptr(C), ptr(d),
                                     ptr(E), ptr(f), layout,
                                     tolerance, max_iter,
                                     &x[0], &res[0], &error, &iterations,
                                     &work[0], work.size(),
                                     &iwork[0], iwork.size());
    }
};

/* column-major rows x cols -> row-major */
template <typename T>
static std::vector<T> to_row_major(const std::vector<T>& M, int rows, int cols)
{
    std::vector<T> R(M.size());
    int i, j;
    for (i = 0; i < rows; ++i)
    {
        for (j = 0; j < cols; ++j)
        {
            R[(size_t)(i * cols + j)] = M[(size_t)(i + j * rows)];
        }
    }
    return R;
}

template <typename T>
static bool bit_equal(const std::vector<T>& a, const std::vector<T>& b)
{
    return a.size() == b.size() &&
           (a.empty() || memcmp(&a[0], &b[0], a.size() * sizeof(T)) == 0);
}

template <typename T>
static bool bit_equal(T a, T b)
{
    return memcmp(&a, &b, sizeof(T)) == 0;
}

/* ------------------------------------------------------------------------ */
/* differential: cl1_solve_*() == cl1_c_*() on the hand packed tableau       */
/* ------------------------------------------------------------------------ */

/* The same problem through the low level interface, on a hand packed Q. */
template <typename T>
struct LowLevelResult
{
    int kode, iter;
    std::vector<T> x, res;
    T error;
};

template <typename T>
static LowLevelResult<T> solve_low_level(const SolveProblem<T>& p, T tol,
                                         int max_iter)
{
    const int k = p.k, l = p.l, m = p.m, n = p.n;
    const int klmd = k + l + m, klm2d = klmd + 2;
    const int nklmd = n + klmd + 2, n2d = n + 2;
    std::vector<T>   q((size_t)(klm2d * n2d), (T)0);
    std::vector<T>   cu((size_t)(2 * nklmd), (T)0);
    std::vector<int> iu((size_t)(2 * nklmd), 0), s((size_t)klmd, 0);
    LowLevelResult<T> r;
    int i, j;

    for (j = 0; j < n; ++j)
    {
        for (i = 0; i < k; ++i) q[(size_t)(i + j*klm2d)]         = p.A[(size_t)(i + j*k)];
        for (i = 0; i < l; ++i) q[(size_t)(k + i + j*klm2d)]     = p.C[(size_t)(i + j*l)];
        for (i = 0; i < m; ++i) q[(size_t)(k + l + i + j*klm2d)] = p.E[(size_t)(i + j*m)];
    }
    for (i = 0; i < k; ++i) q[(size_t)(i + n*klm2d)]         = p.b[(size_t)i];
    for (i = 0; i < l; ++i) q[(size_t)(k + i + n*klm2d)]     = p.d[(size_t)i];
    for (i = 0; i < m; ++i) q[(size_t)(k + l + i + n*klm2d)] = p.f[(size_t)i];

    r.kode  = 0;
    r.iter  = (max_iter > 0) ? max_iter : 10 * klmd;
    r.error = 0;
    r.x.assign((size_t)n2d, (T)0);
    r.res.assign((size_t)klmd, (T)0);
    Cl1Solver<T>::cl1_c(k, l, m, n, klmd, klm2d, nklmd, n2d, &q[0], &r.kode,
                        tol, &r.iter, &r.x[0], &r.res[0], &r.error,
                        &cu[0], &iu[0], &s[0]);
    r.x.resize((size_t)n);
    return r;
}

TEST_TYPED(solve_matches_low_level_interface_bit_exact)
{
    TestRandom rng(4711u);
    int trial;

    for (trial = 0; trial < 3000; ++trial)
    {
        const int k = rng.next_int(1, 8);
        const int l = rng.next_int(0, 3);
        const int m = rng.next_int(0, 4);
        const int n = rng.next_int(1, 5);
        const bool integers = (trial % 3) == 0;
        /* now and then a budget that is too small */
        const int max_iter = (trial % 7 == 0) ? rng.next_int(1, 3) : 0;
        const T tol = (T)Cl1Solver<T>::solver_tol();

        SolveProblem<T> p(k, l, m, n);
        p.randomize(rng, integers);
        const cl1_result_t result = p.solve(CL1_COL_MAJOR, tol, max_iter);

        const LowLevelResult<T> low = solve_low_level(p, tol, max_iter);

        if ((int)result != low.kode || p.iterations != low.iter ||
            !bit_equal(p.x, low.x) || !bit_equal(p.res, low.res) ||
            !bit_equal(p.error, low.error))
        {
            test_fail(__FILE__, __LINE__,
                      "trial %i (k=%i l=%i m=%i n=%i): cl1_solve differs "
                      "from cl1_c (kode %i vs %i, iter %i vs %i)",
                      trial, k, l, m, n, (int)result, low.kode,
                      p.iterations, low.iter);
            return;
        }
    }
}

/* ------------------------------------------------------------------------ */
/* result check                                                              */
/* ------------------------------------------------------------------------ */

/* values that make the float solver struggle: zeros, small integers (ties),
   values near the tolerance and large values in the same problem */
template <typename T>
static void fill_badly_scaled(TestRandom& rng, std::vector<T>& v)
{
    size_t i;
    for (i = 0; i < v.size(); ++i)
    {
        switch (rng.next_int(0, 9))
        {
        case 0:  v[i] = 0; break;
        case 1:
        case 2:  v[i] = (T)rng.next_int(-3, 3); break;
        case 3:  v[i] = (T)(rng.next_double(-1.0, 1.0) * 1e-6); break;
        case 4:  v[i] = (T)(rng.next_double(-1.0, 1.0) * 1e4); break;
        default: v[i] = (T)rng.next_double(-5.0, 5.0); break;
        }
    }
}

/* largest deviation of rows 0..rows-1 (column-major M) from the reported
   residuals r and from the constraints (kind 1: = , kind 2: <=), relative to
   |v_i| + max|x| * sum_j |M_ij|; the scales and |residuals| of the objective
   rows are summed up. An independent implementation in double of what the
   result check in cl1_solve_*() tests. */
template <typename T>
static double row_deviation(const std::vector<T>& M, const std::vector<T>& v,
                            int rows, int n, const std::vector<T>& x,
                            double xmax, const T* r, int kind,
                            double* abs_sum, double* scale_sum)
{
    double worst = 0;
    int i, j;

    for (i = 0; i < rows; ++i)
    {
        double rec = (double)v[(size_t)i];
        double row_abs = 0;
        for (j = 0; j < n; ++j)
        {
            const double mij = (double)M[(size_t)(i + j * rows)];
            rec     -= mij * (double)x[(size_t)j];
            row_abs += fabs(mij);
        }
        const double scale = fabs((double)v[(size_t)i]) + xmax * row_abs;
        double dev = fabs(rec - (double)r[i]);
        if (kind == 1 && fabs(rec) > dev) dev = fabs(rec);
        if (kind == 2 && -rec > dev)      dev = -rec;
        if (abs_sum != NULL)
        {
            *abs_sum   += fabs(rec);
            *scale_sum += scale;
        }
        if (dev > 0)
        {
            const double rel = (scale > 0) ? dev / scale : 1e300;
            if (rel > worst) worst = rel;
        }
    }
    return worst;
}

template <typename T>
static double result_deviation(const SolveProblem<T>& p)
{
    double xmax = 0, abs_sum = 0, scale_sum = 0, worst, dev;
    size_t j;

    for (j = 0; j < p.x.size(); ++j)
    {
        if (fabs((double)p.x[j]) > xmax) xmax = fabs((double)p.x[j]);
    }
    worst = row_deviation(p.A, p.b, p.k, p.n, p.x, xmax, &p.res[0], 0,
                          &abs_sum, &scale_sum);
    dev = row_deviation(p.C, p.d, p.l, p.n, p.x, xmax, &p.res[0] + p.k, 1,
                        NULL, NULL);
    if (dev > worst) worst = dev;
    dev = row_deviation(p.E, p.f, p.m, p.n, p.x, xmax, &p.res[0] + p.k + p.l,
                        2, NULL, NULL);
    if (dev > worst) worst = dev;
    dev = fabs((double)p.error - abs_sum);
    if (dev > 0)
    {
        dev = (scale_sum > 0) ? dev / scale_sum : 1e300;
        if (dev > worst) worst = dev;
    }
    return worst;
}

/* The result check changes nothing but the return code, and only from
   CL1_OPT_SOL_FOUND to CL1_ROUNDING_ERRORS: a result that passes satisfies
   the data within the check tolerance, a flagged one clearly does not. On
   badly scaled problems the float solver does produce broken "optimal"
   results, and the check has to catch some of them. */
TEST_TYPED(solve_result_check_flags_only_broken_results)
{
    const double rtol = (sizeof(T) == sizeof(double))
                      ? CL1_RESULT_CHECK_TOLERANCE
                      : CL1_RESULT_CHECK_TOLERANCE_FLOAT;
    TestRandom rng(2718u);
    int trial, flagged = 0;

    for (trial = 0; trial < 4000; ++trial)
    {
        const int k = rng.next_int(1, 10);
        const int l = rng.next_int(0, 3);
        const int m = rng.next_int(0, 4);
        const int n = rng.next_int(1, 5);
        const T tol = (T)Cl1Solver<T>::solver_tol();

        SolveProblem<T> p(k, l, m, n);
        fill_badly_scaled(rng, p.A);
        fill_badly_scaled(rng, p.b);
        fill_badly_scaled(rng, p.C);
        fill_badly_scaled(rng, p.d);
        fill_badly_scaled(rng, p.E);
        fill_badly_scaled(rng, p.f);

        const cl1_result_t result = p.solve(CL1_COL_MAJOR, tol);
        const LowLevelResult<T> low = solve_low_level(p, tol, 0);

        if (p.iterations != low.iter || !bit_equal(p.x, low.x) ||
            !bit_equal(p.res, low.res) || !bit_equal(p.error, low.error))
        {
            test_fail(__FILE__, __LINE__,
                      "trial %i (k=%i l=%i m=%i n=%i): the result check "
                      "changed an output", trial, k, l, m, n);
            return;
        }
        if (low.kode != CL1_OPT_SOL_FOUND)
        {
            if ((int)result != low.kode)
            {
                test_fail(__FILE__, __LINE__,
                          "trial %i: kode %i, but cl1_solve returned %i",
                          trial, low.kode, (int)result);
                return;
            }
            continue;
        }

        const double dev = result_deviation(p);
        if (result == CL1_OPT_SOL_FOUND)
        {
            if (!(dev <= 2 * rtol))
            {
                test_fail(__FILE__, __LINE__,
                          "trial %i (k=%i l=%i m=%i n=%i): accepted a result "
                          "that deviates by %g", trial, k, l, m, n, dev);
                return;
            }
        }
        else if (result == CL1_ROUNDING_ERRORS)
        {
            if (!(dev > 0.5 * rtol))
            {
                test_fail(__FILE__, __LINE__,
                          "trial %i (k=%i l=%i m=%i n=%i): flagged a result "
                          "that deviates by only %g", trial, k, l, m, n, dev);
                return;
            }
            ++flagged;
        }
        else
        {
            test_fail(__FILE__, __LINE__, "trial %i: unexpected result %i",
                      trial, (int)result);
            return;
        }
    }

    if (sizeof(T) == sizeof(float))
    {
        /* about 1 in 70 of these problems ends in a broken float result */
        REQUIRE_TRUE(flagged > 0);
    }
}

/* A NaN in the data must not come back as an optimal solution. */
TEST_TYPED(solve_result_check_rejects_nan)
{
    SolveProblem<T> p(3, 0, 0, 2);
    const T nan = std::numeric_limits<T>::quiet_NaN();

    p.A[0] = 1; p.A[1] = 1; p.A[2] = 1;   /* column-major 3 x 2 */
    p.A[3] = 0; p.A[4] = 1; p.A[5] = 2;
    p.b[0] = 1; p.b[1] = nan; p.b[2] = 3;

    const cl1_result_t result = p.solve();
    REQUIRE_TRUE(result != CL1_OPT_SOL_FOUND);
}

/* An equality constraint whose coefficients are all below the pivot
   tolerance: the solver can not pivot on that row, drops the constraint
   silently and reports the unconstrained fit as optimal. The result check
   sees C x != d and reports rounding errors instead. */
TEST_TYPED(solve_result_check_catches_a_dropped_equality)
{
    SolveProblem<T> p(8, 1, 0, 2);
    const T s = (T)1e-12;
    int i;

    for (i = 0; i < 8; ++i)
    {
        p.A[(size_t)i]     = 1;          /* column-major 8 x 2 */
        p.A[(size_t)(8 + i)] = (T)i;
        p.b[(size_t)i]     = (T)(1.0 + 0.5 * i + (i == 4 ? 6.0 : 0.0));
    }
    p.C[0] = s;                          /* s*x1 + 2s*x2 = 7s */
    p.C[1] = 2 * s;
    p.d[0] = 7 * s;

    REQUIRE_EQ_INT(p.solve(), CL1_ROUNDING_ERRORS);
    /* x is still written: the line fit that ignores the constraint */
    CHECK_NEAR(p.x[0], 1.0, 1e-4);
    CHECK_NEAR(p.x[1], 0.5, 1e-4);
}

/* A feasible problem: C x = d and E x <= f hold at a random x_true, with a
   little slack in E, so that some inequalities end up active. */
template <typename T>
static void fill_feasible(TestRandom& rng, SolveProblem<T>& p)
{
    std::vector<double> xt((size_t)p.n);
    int i, j;

    for (j = 0; j < p.n; ++j) xt[(size_t)j] = rng.next_double(-2.0, 2.0);
    for (i = 0; i < p.k; ++i)
    {
        double s = 0;
        for (j = 0; j < p.n; ++j)
        {
            p.A[(size_t)(i + j * p.k)] = (T)rng.next_double();
            s += (double)p.A[(size_t)(i + j * p.k)] * xt[(size_t)j];
        }
        p.b[(size_t)i] = (T)(s + rng.next_double(-0.1, 0.1));
    }
    for (i = 0; i < p.l; ++i)
    {
        double s = 0;
        for (j = 0; j < p.n; ++j)
        {
            p.C[(size_t)(i + j * p.l)] = (T)rng.next_double();
            s += (double)p.C[(size_t)(i + j * p.l)] * xt[(size_t)j];
        }
        p.d[(size_t)i] = (T)s;
    }
    for (i = 0; i < p.m; ++i)
    {
        double s = 0;
        for (j = 0; j < p.n; ++j)
        {
            p.E[(size_t)(i + j * p.m)] = (T)rng.next_double();
            s += (double)p.E[(size_t)(i + j * p.m)] * xt[(size_t)j];
        }
        p.f[(size_t)i] = (T)(s + rng.next_double(0.0, 0.1));
    }
}

/* the same problem without row `row` of E, f */
template <typename T>
static SolveProblem<T> without_e_row(const SolveProblem<T>& p, int row)
{
    SolveProblem<T> q(p.k, p.l, p.m - 1, p.n);
    int i, j;

    q.A = p.A; q.b = p.b; q.C = p.C; q.d = p.d;
    for (i = 0; i < p.m; ++i)
    {
        const int r = (i < row) ? i : i - 1;
        if (i == row) continue;
        for (j = 0; j < p.n; ++j)
        {
            q.E[(size_t)(r + j * q.m)] = p.E[(size_t)(i + j * p.m)];
        }
        q.f[(size_t)r] = p.f[(size_t)i];
    }
    return q;
}

/* f_i = +Inf means "no upper bound": the solver treats E_i x <= +Inf as
   absent, and the result check must accept that. Same objective as the
   problem without that row. */
TEST_TYPED(solve_inf_upper_bound_is_no_constraint)
{
    const double rel = (sizeof(T) == sizeof(double)) ? 1e-9 : 1e-4;
    TestRandom rng(4242u);
    int trial;

    for (trial = 0; trial < 1000; ++trial)
    {
        const int k = rng.next_int(2, 10);
        const int m = rng.next_int(1, 4);
        const int n = rng.next_int(1, 5);
        const int l = rng.next_int(0, n - 1 < 2 ? n - 1 : 2);
        SolveProblem<T> p(k, l, m, n);
        int row;

        fill_feasible(rng, p);
        row = rng.next_int(0, p.m - 1);
        p.f[(size_t)row] = std::numeric_limits<T>::infinity();

        SolveProblem<T> q = without_e_row(p, row);
        const cl1_result_t rq = q.solve();
        const cl1_result_t rp = p.solve();
        if (rq != CL1_OPT_SOL_FOUND)
        {
            continue; /* rounding trouble of the reduced problem, not ours */
        }
        REQUIRE_EQ_INT(rp, CL1_OPT_SOL_FOUND);
        CHECK_NEAR(p.error, q.error, rel * (1.0 + fabs((double)q.error)));
    }
}

/* f_i = -Inf: E_i x <= -Inf can not hold */
TEST_TYPED(solve_minus_inf_upper_bound_is_infeasible)
{
    TestRandom rng(4343u);
    int trial;

    for (trial = 0; trial < 200; ++trial)
    {
        const int k = rng.next_int(2, 10);
        const int m = rng.next_int(1, 4);
        const int n = rng.next_int(1, 5);
        SolveProblem<T> p(k, 0, m, n);

        fill_feasible(rng, p);
        p.f[(size_t)rng.next_int(0, p.m - 1)] = -std::numeric_limits<T>::infinity();
        REQUIRE_TRUE(p.solve() != CL1_OPT_SOL_FOUND);
    }
}

/* +Inf in f only switches off a finite row: Inf or NaN in that row of E is
   still bad data */
TEST_TYPED(solve_inf_upper_bound_with_non_finite_row_is_rejected)
{
    SolveProblem<T> p(3, 0, 1, 2);
    TestRandom rng(4444u);

    fill_feasible(rng, p);
    p.f[0] = std::numeric_limits<T>::infinity();
    p.E[0] = std::numeric_limits<T>::infinity();
    REQUIRE_TRUE(p.solve() != CL1_OPT_SOL_FOUND);
    p.E[0] = std::numeric_limits<T>::quiet_NaN();
    REQUIRE_TRUE(p.solve() != CL1_OPT_SOL_FOUND);
}

/* NaN and +-Inf anywhere in the data (except +Inf in f, see above): the
   solver terminates within the iteration limit, never reports an optimal
   solution, and (in the sanitizer build) never touches memory outside the
   workspace. */
TEST_TYPED(solve_non_finite_input_never_optimal)
{
    const T bad[3] = { std::numeric_limits<T>::quiet_NaN(),
                       std::numeric_limits<T>::infinity(),
                       -std::numeric_limits<T>::infinity() };
    TestRandom rng(5151u);
    int trial;

    for (trial = 0; trial < 3000; ++trial)
    {
        const int k = rng.next_int(1, 10);
        const int l = rng.next_int(0, 3);
        const int m = rng.next_int(0, 4);
        const int n = rng.next_int(1, 5);
        SolveProblem<T> p(k, l, m, n);
        const int total = p.k * p.n + p.k + p.l * p.n + p.l + p.m * p.n + p.m;
        const int nbad = rng.next_int(1, 3);
        int q;

        fill_feasible(rng, p);
        for (q = 0; q < nbad; ++q)
        {
            int pos = rng.next_int(0, total - 1);
            T v = bad[rng.next_int(0, 2)];
            std::vector<T>* arr[6] = { &p.A, &p.b, &p.C, &p.d, &p.E, &p.f };
            int a = 0;

            while (pos >= (int)arr[a]->size())
            {
                pos -= (int)arr[a]->size();
                ++a;
            }
            if (a == 5 && v > 0)
            {
                v = bad[0]; /* +Inf in f is a valid "no bound" */
            }
            (*arr[a])[(size_t)pos] = v;
        }

        const cl1_result_t r = p.solve();
        REQUIRE_TRUE(r == CL1_NO_SOL_FOUND || r == CL1_ROUNDING_ERRORS ||
                     r == CL1_MAX_ITER);
        REQUIRE_TRUE(p.iterations <= 10 * (p.k + p.l + p.m));
    }
}

/* ------------------------------------------------------------------------ */
/* layout                                                                    */
/* ------------------------------------------------------------------------ */

TEST_TYPED(solve_row_major_matches_column_major_bit_exact)
{
    TestRandom rng(815u);
    int trial;

    for (trial = 0; trial < 1000; ++trial)
    {
        const int k = rng.next_int(1, 8);
        const int l = rng.next_int(0, 3);
        const int m = rng.next_int(0, 4);
        const int n = rng.next_int(1, 5);

        SolveProblem<T> col(k, l, m, n);
        col.randomize(rng, (trial % 2) == 0);

        SolveProblem<T> row = col;
        row.A = to_row_major(col.A, k, n);
        row.C = to_row_major(col.C, l, n);
        row.E = to_row_major(col.E, m, n);

        const cl1_result_t rc = col.solve(CL1_COL_MAJOR);
        const cl1_result_t rr = row.solve(CL1_ROW_MAJOR);

        if (rc != rr || col.iterations != row.iterations ||
            !bit_equal(col.x, row.x) || !bit_equal(col.res, row.res) ||
            !bit_equal(col.error, row.error))
        {
            test_fail(__FILE__, __LINE__,
                      "trial %i (k=%i l=%i m=%i n=%i): row-major result "
                      "differs from column-major", trial, k, l, m, n);
            return;
        }
    }
}

/* A row-major C array, the way an embedded user would write it, solved and
   checked against the independent brute force reference. */
TEST(solve_row_major_c_arrays_against_reference)
{
    /* line fit y = x0 + x1*t through 6 points, one gross outlier,
       subject to x0 + x1 >= 1  (written as -x0 - x1 <= -1) */
    const double A[6][2] = { {1, 0}, {1, 1}, {1, 2}, {1, 3}, {1, 4}, {1, 5} };
    const double b[6]    = { 0.1, 1.0, 2.1, 2.9, 40.0, 5.1 };
    const double E[1][2] = { {-1, -1} };
    const double f[1]    = { -1.0 };
    double x[2], res[7], error;
    double work[CL1_WORK_LEN(6, 0, 1, 2)];
    int    iwork[CL1_IWORK_LEN(6, 0, 1, 2)];
    int    iterations;

    const cl1_result_t r = cl1_solve_double(
        6, 0, 1, 2, &A[0][0], b, NULL, NULL, &E[0][0], f, CL1_ROW_MAJOR,
        0, 0, x, res, &error, &iterations,
        work, sizeof(work) / sizeof(work[0]),
        iwork, sizeof(iwork) / sizeof(iwork[0]));
    REQUIRE_EQ_INT(r, CL1_OPT_SOL_FOUND);

    Eigen::MatrixXd Ae(6, 2), Ee(1, 2);
    Eigen::VectorXd be(6), fe(1), xe(2);
    int i;
    for (i = 0; i < 6; ++i)
    {
        Ae(i, 0) = A[i][0];
        Ae(i, 1) = A[i][1];
        be(i)    = b[i];
    }
    Ee(0, 0) = E[0][0];
    Ee(0, 1) = E[0][1];
    fe(0)    = f[0];
    xe(0)    = x[0];
    xe(1)    = x[1];

    const L1ReferenceResult ref = l1_reference(Ae, be, NULL, NULL, &Ee, &fe);
    REQUIRE_TRUE(ref.found);
    CHECK_NEAR(error, ref.objective, 1e-9);
    CHECK_NEAR(l1_objective(Ae, be, xe), ref.objective, 1e-9);
    CHECK_LE(-x[0] - x[1], -1.0, 1e-9);

    /* residual layout [b - A*x ; f - E*x] */
    for (i = 0; i < 6; ++i)
    {
        CHECK_NEAR(res[i], b[i] - (A[i][0]*x[0] + A[i][1]*x[1]), 1e-9);
    }
    CHECK_NEAR(res[6], f[0] - (E[0][0]*x[0] + E[0][1]*x[1]), 1e-9);
    CHECK_TRUE(iterations > 0);
}

/* ------------------------------------------------------------------------ */
/* inputs, outputs, defaults                                                 */
/* ------------------------------------------------------------------------ */

TEST_TYPED(solve_does_not_modify_inputs)
{
    TestRandom rng(99u);
    SolveProblem<T> p(7, 2, 3, 3);
    p.randomize(rng, false);
    const SolveProblem<T> before = p;

    p.solve();

    CHECK_TRUE(bit_equal(p.A, before.A));
    CHECK_TRUE(bit_equal(p.b, before.b));
    CHECK_TRUE(bit_equal(p.C, before.C));
    CHECK_TRUE(bit_equal(p.d, before.d));
    CHECK_TRUE(bit_equal(p.E, before.E));
    CHECK_TRUE(bit_equal(p.f, before.f));
}

TEST_TYPED(solve_optional_outputs_may_be_null)
{
    TestRandom rng(7u);
    SolveProblem<T> p(6, 1, 2, 2);
    p.randomize(rng, false);
    const cl1_result_t full = p.solve();

    std::vector<T> x((size_t)p.n);
    const cl1_result_t bare = Cl1Solver<T>::solve_c(
        p.k, p.l, p.m, p.n, &p.A[0], &p.b[0], &p.C[0], &p.d[0],
        &p.E[0], &p.f[0], CL1_COL_MAJOR, (T)Cl1Solver<T>::solver_tol(), 0,
        &x[0], NULL, NULL, NULL,
        &p.work[0], p.work.size(), &p.iwork[0], p.iwork.size());

    CHECK_EQ_INT(bare, full);
    CHECK_TRUE(bit_equal(x, p.x));
}

TEST_TYPED(solve_c_and_e_may_be_null_when_empty)
{
    TestRandom rng(3u);
    SolveProblem<T> p(5, 0, 0, 2);
    p.randomize(rng, false);

    /* l == m == 0: C, d, E, f are NULL (empty vectors) */
    CHECK_EQ_INT(p.solve(), CL1_OPT_SOL_FOUND);

    /* and if they are passed anyway with l == m == 0 they are ignored */
    const T junk[4] = { (T)1, (T)2, (T)3, (T)4 };
    std::vector<T> x((size_t)p.n);
    const cl1_result_t r = Cl1Solver<T>::solve_c(
        p.k, 0, 0, p.n, &p.A[0], &p.b[0], junk, junk, junk, junk,
        CL1_COL_MAJOR, (T)Cl1Solver<T>::solver_tol(), 0,
        &x[0], NULL, NULL, NULL,
        &p.work[0], p.work.size(), &p.iwork[0], p.iwork.size());
    CHECK_EQ_INT(r, CL1_OPT_SOL_FOUND);
    CHECK_TRUE(bit_equal(x, p.x));
}

TEST_TYPED(solve_defaults_for_tolerance_and_iterations)
{
    TestRandom rng(11u);
    SolveProblem<T> p(8, 1, 2, 3);
    p.randomize(rng, false);

    const T default_tol = (sizeof(T) == sizeof(float))
                        ? (T)CL1_DEFAULT_TOLERANCE_FLOAT
                        : (T)CL1_DEFAULT_TOLERANCE;
    const int default_iter = 10 * (p.k + p.l + p.m);

    SolveProblem<T> explicit_args = p;
    const cl1_result_t re = explicit_args.solve(CL1_COL_MAJOR, default_tol,
                                                default_iter);

    const T   tols[]  = { (T)0, (T)-1 };
    const int iters[] = { 0, -5 };
    int i;
    for (i = 0; i < 2; ++i)
    {
        SolveProblem<T> q = p;
        const cl1_result_t rd = q.solve(CL1_COL_MAJOR, tols[i], iters[i]);
        CHECK_EQ_INT(rd, re);
        CHECK_EQ_INT(q.iterations, explicit_args.iterations);
        CHECK_TRUE(bit_equal(q.x, explicit_args.x));
    }
}

TEST_TYPED(solve_max_iterations_reached)
{
    TestRandom rng(5u);
    SolveProblem<T> p(12, 0, 0, 4);
    p.randomize(rng, false);

    CHECK_EQ_INT(p.solve(CL1_COL_MAJOR, (T)Cl1Solver<T>::solver_tol(), 1),
                 CL1_MAX_ITER);
    CHECK_EQ_INT(p.iterations, 1);
}

/* ------------------------------------------------------------------------ */
/* workspace                                                                 */
/* ------------------------------------------------------------------------ */

TEST(solve_workspace_size_macros)
{
    /* the formula of Algorithm 552: Q, X, RES, CU and IU, S */
    const int k = 7, l = 2, m = 3, n = 4;
    const int klmd = k + l + m, nklmd = n + klmd + 2;
    CHECK_EQ_INT(CL1_WORK_LEN(k, l, m, n),
                 (klmd + 2) * (n + 2) + (n + 2) + klmd + 2 * nklmd);
    CHECK_EQ_INT(CL1_IWORK_LEN(k, l, m, n), 2 * nklmd + klmd);

    /* usable as a compile time constant */
    static double work[CL1_WORK_LEN(3, 0, 0, 1)];
    CHECK_EQ_INT(sizeof(work) / sizeof(work[0]), CL1_WORK_LEN(3, 0, 0, 1));
}

TEST_TYPED(solve_stays_inside_the_workspace)
{
    TestRandom rng(21u);
    SolveProblem<T> p(9, 2, 3, 3);
    p.randomize(rng, false);

    const size_t guard = 16;
    const size_t wl = p.work.size(), iwl = p.iwork.size();
    std::vector<T>   work(wl + guard, (T)12345);
    std::vector<int> iwork(iwl + guard, 12345);

    const cl1_result_t r = Cl1Solver<T>::solve_c(
        p.k, p.l, p.m, p.n, &p.A[0], &p.b[0], &p.C[0], &p.d[0],
        &p.E[0], &p.f[0], CL1_COL_MAJOR, (T)Cl1Solver<T>::solver_tol(), 0,
        &p.x[0], &p.res[0], NULL, NULL, &work[0], wl, &iwork[0], iwl);
    CHECK_TRUE(r <= CL1_MAX_ITER);

    size_t i;
    for (i = 0; i < guard; ++i)
    {
        CHECK_TRUE(work[wl + i] == (T)12345);
        CHECK_EQ_INT(iwork[iwl + i], 12345);
    }
}

TEST_TYPED(solve_rejects_a_too_small_workspace)
{
    SolveProblem<T> p(4, 1, 1, 2);
    TestRandom rng(1u);
    p.randomize(rng, false);
    const T tol = (T)Cl1Solver<T>::solver_tol();
    const T sentinel = (T)-777;
    p.x.assign(p.x.size(), sentinel);

#define SOLVE_WS(work_, wl_, iwork_, iwl_)                                    \
    Cl1Solver<T>::solve_c(p.k, p.l, p.m, p.n, &p.A[0], &p.b[0], &p.C[0],      \
                          &p.d[0], &p.E[0], &p.f[0], CL1_COL_MAJOR, tol, 0,   \
                          &p.x[0], &p.res[0], NULL, NULL,                     \
                          work_, wl_, iwork_, iwl_)

    const size_t wl = p.work.size(), iwl = p.iwork.size();
    CHECK_EQ_INT(SOLVE_WS(&p.work[0], wl - 1, &p.iwork[0], iwl), CL1_WORKSPACE_TOO_SMALL);
    CHECK_EQ_INT(SOLVE_WS(&p.work[0], wl, &p.iwork[0], iwl - 1), CL1_WORKSPACE_TOO_SMALL);
    CHECK_EQ_INT(SOLVE_WS(NULL, wl, &p.iwork[0], iwl), CL1_WORKSPACE_TOO_SMALL);
    CHECK_EQ_INT(SOLVE_WS(&p.work[0], wl, NULL, iwl), CL1_WORKSPACE_TOO_SMALL);
#undef SOLVE_WS

    /* nothing was written */
    size_t i;
    for (i = 0; i < p.x.size(); ++i)
    {
        CHECK_TRUE(p.x[i] == sentinel);
    }
}

/* ------------------------------------------------------------------------ */
/* argument checks                                                           */
/* ------------------------------------------------------------------------ */

TEST_TYPED(solve_rejects_invalid_dimensions)
{
    T A[4] = { 1, 2, 3, 4 }, b[2] = { 1, 2 }, x[2];
    std::vector<T>   work(1000);
    std::vector<int> iwork(1000);
    const T tol = (T)Cl1Solver<T>::solver_tol();

#define SOLVE_DIM(k_, l_, m_, n_)                                             \
    Cl1Solver<T>::solve_c(k_, l_, m_, n_, A, b, A, b, A, b, CL1_COL_MAJOR,    \
                          tol, 0, x, NULL, NULL, NULL,                        \
                          &work[0], work.size(), &iwork[0], iwork.size())

    CHECK_EQ_INT(SOLVE_DIM(0, 0, 0, 2),  CL1_MATRIX_DIM_INVALID);
    CHECK_EQ_INT(SOLVE_DIM(-1, 0, 0, 2), CL1_MATRIX_DIM_INVALID);
    CHECK_EQ_INT(SOLVE_DIM(2, 0, 0, 0),  CL1_MATRIX_DIM_INVALID);
    CHECK_EQ_INT(SOLVE_DIM(2, -1, 0, 2), CL1_MATRIX_DIM_INVALID);
    CHECK_EQ_INT(SOLVE_DIM(2, 0, -1, 2), CL1_MATRIX_DIM_INVALID);
    /* sizes whose sum overflows int */
    CHECK_EQ_INT(SOLVE_DIM(INT_MAX, 0, 0, 2), CL1_MATRIX_DIM_INVALID);
    CHECK_EQ_INT(SOLVE_DIM(2, INT_MAX - 3, 0, 2), CL1_MATRIX_DIM_INVALID);
    /* valid sizes are fine with this workspace */
    CHECK_EQ_INT(SOLVE_DIM(2, 0, 0, 2), CL1_OPT_SOL_FOUND);
#undef SOLVE_DIM
}

TEST_TYPED(solve_rejects_invalid_arguments)
{
    T A[4] = { 1, 0, 0, 1 }, b[2] = { 1, 2 }, x[2];
    T C[2] = { 1, 1 }, d[1] = { 3 };
    std::vector<T>   work(1000);
    std::vector<int> iwork(1000);
    const T tol = (T)Cl1Solver<T>::solver_tol();

#define SOLVE_ARGS(l_, m_, A_, b_, C_, d_, E_, f_, layout_, x_)               \
    Cl1Solver<T>::solve_c(2, l_, m_, 2, A_, b_, C_, d_, E_, f_, layout_,      \
                          tol, 0, x_, NULL, NULL, NULL,                       \
                          &work[0], work.size(), &iwork[0], iwork.size())

    CHECK_EQ_INT(SOLVE_ARGS(0, 0, NULL, b, NULL, NULL, NULL, NULL, CL1_COL_MAJOR, x), CL1_INVALID_ARGUMENT);
    CHECK_EQ_INT(SOLVE_ARGS(0, 0, A, NULL, NULL, NULL, NULL, NULL, CL1_COL_MAJOR, x), CL1_INVALID_ARGUMENT);
    CHECK_EQ_INT(SOLVE_ARGS(0, 0, A, b, NULL, NULL, NULL, NULL, CL1_COL_MAJOR, NULL), CL1_INVALID_ARGUMENT);
    CHECK_EQ_INT(SOLVE_ARGS(1, 0, A, b, NULL, d, NULL, NULL, CL1_COL_MAJOR, x), CL1_INVALID_ARGUMENT);
    CHECK_EQ_INT(SOLVE_ARGS(1, 0, A, b, C, NULL, NULL, NULL, CL1_COL_MAJOR, x), CL1_INVALID_ARGUMENT);
    CHECK_EQ_INT(SOLVE_ARGS(0, 1, A, b, NULL, NULL, NULL, d, CL1_COL_MAJOR, x), CL1_INVALID_ARGUMENT);
    CHECK_EQ_INT(SOLVE_ARGS(0, 1, A, b, NULL, NULL, C, NULL, CL1_COL_MAJOR, x), CL1_INVALID_ARGUMENT);
    /* an unknown layout is checked in c_smoke.c: creating an out of range
       enum value is fine in C but undefined behaviour in C++ */

    /* and the same calls with everything in place succeed */
    CHECK_EQ_INT(SOLVE_ARGS(1, 0, A, b, C, d, NULL, NULL, CL1_COL_MAJOR, x), CL1_OPT_SOL_FOUND);
    CHECK_EQ_INT(SOLVE_ARGS(0, 1, A, b, NULL, NULL, C, d, CL1_ROW_MAJOR, x), CL1_OPT_SOL_FOUND);
#undef SOLVE_ARGS
}
