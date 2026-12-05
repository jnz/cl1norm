/**
 * @file test_differential.cpp
 *
 * Differential test against the frozen pre-refactoring implementation in
 * reference/cl1_reference_impl.cpp.
 *
 * The other test files check that cl1norm computes a *correct* L1 solution.
 * This one checks something stricter and much more useful while restructuring
 * the solver: that it computes the *identical* result, bit for bit, on a large
 * randomized corpus. Everything is compared -- the return code, the iteration
 * count, the solution, the residuals, the error, and the complete scratch
 * state (the q tableau and the cu/iu/s workspaces), because a divergence shows
 * up in the tableau long before it becomes visible in the solution.
 *
 * The corpus deliberately includes degenerate and awkward cases: rank
 * deficient matrices, duplicated rows, zero rows, exact ties in the ratio
 * test, values that straddle the tolerance, infeasible constraint sets and
 * iteration budgets that are too small.
 */

#include "test_framework.h"
#include "cl1_typed.h"
#include "l1_reference.h"          /* TestRandom */
#include "reference/cl1_reference.h"

#include <string.h>
#include <vector>

/* ------------------------------------------------------------------------ */
/* dispatch to the frozen reference implementation                           */
/* ------------------------------------------------------------------------ */

static void cl1_ref_dispatch(const int *k, const int *l, const int *m,
                             const int *n, const int *klmd, const int *klm2d,
                             const int *nklmd, const int *n2d, double *q,
                             int *kode, const double *toler, int *iter,
                             double *x, double *res, double *error,
                             double *cu, int *iu, int *s)
{
    cl1_reference_double(k, l, m, n, klmd, klm2d, nklmd, n2d, q, kode, toler,
                         iter, x, res, error, cu, iu, s);
}

/* The float solver accumulates its row sums in float unless the core is
   built with CL1_FLOAT_DOUBLE_ACCUMULATOR; the test binary has to be built
   with the same setting (see the Makefile) to pick the matching oracle. */
static void cl1_ref_dispatch(const int *k, const int *l, const int *m,
                             const int *n, const int *klmd, const int *klm2d,
                             const int *nklmd, const int *n2d, float *q,
                             int *kode, const float *toler, int *iter,
                             float *x, float *res, float *error,
                             float *cu, int *iu, int *s)
{
#ifdef CL1_FLOAT_DOUBLE_ACCUMULATOR
    cl1_reference_float(k, l, m, n, klmd, klm2d, nklmd, n2d, q, kode, toler,
                        iter, x, res, error, cu, iu, s);
#else
    cl1_reference_float_float_acc(k, l, m, n, klmd, klm2d, nklmd, n2d, q, kode,
                                  toler, iter, x, res, error, cu, iu, s);
#endif
}

/* ------------------------------------------------------------------------ */
/* one problem instance, held twice so both implementations get identical    */
/* input and their full output state can be compared                         */
/* ------------------------------------------------------------------------ */

template <typename T>
struct DiffCase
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

    void allocate(int k_, int l_, int m_, int n_)
    {
        k = k_; l = l_; m = m_; n = n_;
        klmd  = k + l + m;
        klm2d = klmd + 2;
        nklmd = n + klmd + 2;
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

    void run_current(void)
    {
        Cl1Solver<T>::cl1_c(k, l, m, n, klmd, klm2d, nklmd, n2d,
                            &q[0], &kode, toler, &iter, &x[0], &res[0],
                            &error, &cu[0], &iu[0], &s[0]);
    }

    void run_reference(void)
    {
        cl1_ref_dispatch(&k, &l, &m, &n, &klmd, &klm2d, &nklmd, &n2d,
                         &q[0], &kode, &toler, &iter, &x[0], &res[0],
                         &error, &cu[0], &iu[0], &s[0]);
    }
};

/* bit-exact comparison; memcmp is deliberate, a NaN produced by both
   implementations has the same bit pattern and must compare equal */
template <typename V>
static bool same_bits(const std::vector<V>& a, const std::vector<V>& b)
{
    if (a.size() != b.size())
    {
        return false;
    }
    if (a.empty())
    {
        return true;
    }
    return memcmp(&a[0], &b[0], a.size() * sizeof(V)) == 0;
}

template <typename V>
static int first_difference(const std::vector<V>& a, const std::vector<V>& b)
{
    for (size_t i = 0; i < a.size() && i < b.size(); i++)
    {
        if (memcmp(&a[i], &b[i], sizeof(V)) != 0)
        {
            return (int)i;
        }
    }
    return -1;
}

/* ------------------------------------------------------------------------ */
/* corpus generation                                                         */
/* ------------------------------------------------------------------------ */

/* a value generator that produces the awkward cases on purpose */
template <typename T>
static T sample_value(TestRandom& rng)
{
    switch (rng.next_int(0, 9))
    {
    case 0:  return (T)0;                                  /* exact zero    */
    case 1:  return (T)rng.next_int(-3, 3);                /* small integer */
    case 2:  return (T)rng.next_int(-3, 3);                /* ties          */
    case 3:  return (T)(rng.next_double(-1.0, 1.0) * 1e-6);/* near tolerance*/
    case 4:  return (T)(rng.next_double(-1.0, 1.0) * 1e4); /* large         */
    default: return (T)rng.next_double(-5.0, 5.0);         /* generic       */
    }
}

/**
 * Builds one random problem into both copies and returns a short description
 * for the failure message.
 */
template <typename T>
static void build_case(TestRandom& rng, DiffCase<T>& a, DiffCase<T>& b,
                       int trial)
{
    const int n = rng.next_int(1, 5);
    const int k = rng.next_int(1, 10);
    const int l = rng.next_int(0, 3);
    const int m = rng.next_int(0, 4);

    a.allocate(k, l, m, n);
    b.allocate(k, l, m, n);

    const int rows = k + l + m;

    /* fill the [A b; C d; E f] block */
    for (int i = 0; i < rows; i++)
    {
        for (int j = 0; j <= n; j++)
        {
            const T v = sample_value<T>(rng);
            a.q[(size_t)i + (size_t)j * (size_t)a.klm2d] = v;
            b.q[(size_t)i + (size_t)j * (size_t)b.klm2d] = v;
        }
    }

    /* every so often make the system rank deficient by duplicating a row,
       which is what drives the artificial variable handling in phase 1 */
    if (rows >= 2 && rng.next_int(0, 3) == 0)
    {
        const int src = rng.next_int(0, rows - 1);
        int dst = rng.next_int(0, rows - 1);
        if (dst == src)
        {
            dst = (src + 1) % rows;
        }
        const T scale = (T)rng.next_int(1, 3);
        for (int j = 0; j <= n; j++)
        {
            const T v = scale * a.q[(size_t)src + (size_t)j * (size_t)a.klm2d];
            a.q[(size_t)dst + (size_t)j * (size_t)a.klm2d] = v;
            b.q[(size_t)dst + (size_t)j * (size_t)b.klm2d] = v;
        }
    }

    /* occasionally a completely zero row */
    if (rng.next_int(0, 7) == 0)
    {
        const int z = rng.next_int(0, rows - 1);
        for (int j = 0; j <= n; j++)
        {
            a.q[(size_t)z + (size_t)j * (size_t)a.klm2d] = (T)0;
            b.q[(size_t)z + (size_t)j * (size_t)b.klm2d] = (T)0;
        }
    }

    /* kode = 1 exercises the implicit sign restrictions */
    if (rng.next_int(0, 2) == 0)
    {
        a.kode = 1;
        b.kode = 1;
        for (int j = 0; j < n; j++)
        {
            const T v = (T)rng.next_int(-1, 1);
            a.x[(size_t)j] = v;
            b.x[(size_t)j] = v;
        }
        for (int i = 0; i < k; i++)
        {
            const T v = (T)rng.next_int(-1, 1);
            a.res[(size_t)i] = v;
            b.res[(size_t)i] = v;
        }
    }

    /* a tight budget every now and then, to cover the CL1_MAX_ITER exit */
    if (rng.next_int(0, 5) == 0)
    {
        const int budget = rng.next_int(1, 4);
        a.iter = budget;
        b.iter = budget;
    }

    /* and a coarser tolerance, which changes which pivots are rejected */
    if (rng.next_int(0, 4) == 0)
    {
        const T t = (T)(Cl1Solver<T>::solver_tol() * 1e3);
        a.toler = t;
        b.toler = t;
    }

    (void)trial;
}

/**
 * Runs `trials` random problems through both implementations and compares
 * every output and workspace array bit for bit.
 */
template <typename T>
static void run_differential(unsigned int seed, int trials)
{
    TestRandom rng(seed);

    for (int trial = 0; trial < trials; trial++)
    {
        DiffCase<T> cur;
        DiffCase<T> ref;

        build_case(rng, cur, ref, trial);

        cur.run_current();
        ref.run_reference();

        const char* what = NULL;
        int where = -1;

        if (cur.kode != ref.kode)
        {
            test_fail(__FILE__, __LINE__,
                      "%s trial %i (k=%i l=%i m=%i n=%i): kode %i vs %i",
                      Cl1Solver<T>::name(), trial, cur.k, cur.l, cur.m, cur.n,
                      cur.kode, ref.kode);
            return;
        }
        if (cur.iter != ref.iter)
        {
            test_fail(__FILE__, __LINE__,
                      "%s trial %i (k=%i l=%i m=%i n=%i): iter %i vs %i",
                      Cl1Solver<T>::name(), trial, cur.k, cur.l, cur.m, cur.n,
                      cur.iter, ref.iter);
            return;
        }
        if (memcmp(&cur.error, &ref.error, sizeof(T)) != 0)
        {
            test_fail(__FILE__, __LINE__,
                      "%s trial %i (k=%i l=%i m=%i n=%i): error %.17g vs %.17g",
                      Cl1Solver<T>::name(), trial, cur.k, cur.l, cur.m, cur.n,
                      (double)cur.error, (double)ref.error);
            return;
        }

        if      (!same_bits(cur.x,   ref.x))   { what = "x";   where = first_difference(cur.x, ref.x); }
        else if (!same_bits(cur.res, ref.res)) { what = "res"; where = first_difference(cur.res, ref.res); }
        else if (!same_bits(cur.q,   ref.q))   { what = "q";   where = first_difference(cur.q, ref.q); }
        else if (!same_bits(cur.cu,  ref.cu))  { what = "cu";  where = first_difference(cur.cu, ref.cu); }
        else if (!same_bits(cur.iu,  ref.iu))  { what = "iu";  where = first_difference(cur.iu, ref.iu); }
        else if (!same_bits(cur.s,   ref.s))   { what = "s";   where = first_difference(cur.s, ref.s); }

        if (what)
        {
            test_fail(__FILE__, __LINE__,
                      "%s trial %i (k=%i l=%i m=%i n=%i kode=%i): array %s "
                      "differs first at index %i",
                      Cl1Solver<T>::name(), trial, cur.k, cur.l, cur.m, cur.n,
                      cur.kode, what, where);
            return;
        }
    }
}

/* ------------------------------------------------------------------------ */
/* tests                                                                     */
/* ------------------------------------------------------------------------ */

TEST(differential_double_vs_frozen_reference)
{
    run_differential<double>(0x5eed1234u, 20000);
}

TEST(differential_float_vs_frozen_reference)
{
    run_differential<float>(0x5eed1234u, 20000);
}

/* a second, independent seed so a lucky corpus cannot hide a divergence */
TEST(differential_double_second_seed)
{
    run_differential<double>(0xa5a5f00du, 20000);
}

TEST(differential_float_second_seed)
{
    run_differential<float>(0xa5a5f00du, 20000);
}
