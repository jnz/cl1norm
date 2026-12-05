/**
 * @file c_smoke.c
 *
 * Pure C smoke test of the solver core, built and linked with the C compiler
 * only -- no C++ runtime, no Eigen, no heap. It checks what an embedded user
 * relies on: that cl1norm.h is valid C, that cl1norm.c builds and links on
 * its own, and that it solves a problem with statically allocated storage.
 *
 * The real test suite is the C++ binary (test_*.cpp); this only guards the
 * plain C build path, which that binary cannot see, plus the one argument
 * check that cannot be written in C++ (an out of range enum value).
 */

#include "cl1norm.h"

#include <math.h>
#include <stdio.h>

/* problem size: 5 observations of one unknown, plus one inequality */
#define K 5
#define L 0
#define M 1
#define N 1

#define KLMD  (K + L + M)
#define KLM2D (K + L + M + 2)
#define NKLMD (N + K + L + M + 2)
#define N2D   (N + 2)

static int failures = 0;

static void check(int ok, const char *what)
{
    printf("%s: %s\n", ok ? "  ok  " : "FAILED", what);
    if (!ok)
    {
        failures++;
    }
}

/* Fills q column-major (as the solver expects) with
 *   A = ones(5,1), b = [1 2 3 4 100]   -> L1 solution: the median, x = 3
 *   E = 1,         f = limit           -> optional x <= limit
 */
#define FILL_Q(q, limit)                                     \
    do {                                                     \
        int i_;                                              \
        for (i_ = 0; i_ < KLM2D * N2D; i_++) (q)[i_] = 0;    \
        for (i_ = 0; i_ < K; i_++)                           \
        {                                                    \
            (q)[i_]         = 1;          /* A(i,1) */       \
            (q)[i_ + KLM2D] = obs[i_];    /* b(i)   */       \
        }                                                    \
        (q)[K]         = 1;               /* E(1,1) */       \
        (q)[K + KLM2D] = (limit);         /* f(1)   */       \
    } while (0)

static const double obs[K] = { 1, 2, 3, 4, 100 };

static void test_double(void)
{
    static double q[KLM2D * N2D], x[N2D], res[KLMD], cu[2 * NKLMD];
    static int iu[2 * NKLMD], s[KLMD];
    double error;
    int kode, iter;

    /* inactive inequality (x <= 50): plain median */
    FILL_Q(q, 50.0);
    kode = 0;
    iter = 10 * KLMD;
    cl1_c_double(K, L, M, N, KLMD, KLM2D, NKLMD, N2D, q, &kode,
                 CL1_DEFAULT_TOLERANCE, &iter, x, res, &error, cu, iu, s);
    check(kode == CL1_OPT_SOL_FOUND, "double: optimal solution found");
    check(fabs(x[0] - 3.0) < 1e-12, "double: L1 fit is the median");
    check(fabs(error - 101.0) < 1e-12, "double: sum of |residuals|");

    /* active inequality (x <= 2.5) */
    FILL_Q(q, 2.5);
    kode = 0;
    iter = 10 * KLMD;
    cl1_c_double(K, L, M, N, KLMD, KLM2D, NKLMD, N2D, q, &kode,
                 CL1_DEFAULT_TOLERANCE, &iter, x, res, &error, cu, iu, s);
    check(kode == CL1_OPT_SOL_FOUND, "double: constrained, optimal");
    check(fabs(x[0] - 2.5) < 1e-12, "double: inequality is respected");
}

static void test_float(void)
{
    static float q[KLM2D * N2D], x[N2D], res[KLMD], cu[2 * NKLMD];
    static int iu[2 * NKLMD], s[KLMD];
    float error;
    int kode, iter;

    FILL_Q(q, 50.0f);
    kode = 0;
    iter = 10 * KLMD;
    cl1_c_float(K, L, M, N, KLMD, KLM2D, NKLMD, N2D, q, &kode,
                (float)CL1_DEFAULT_TOLERANCE_FLOAT, &iter, x, res, &error,
                cu, iu, s);
    check(kode == CL1_OPT_SOL_FOUND, "float: optimal solution found");
    check(fabs(x[0] - 3.0) < 1e-5, "float: L1 fit is the median");
}

/* The convenience interface the way an embedded user would call it: row-major
   C arrays, statically sized workspace, no heap. */
static void test_solve_row_major(void)
{
    /* y = x0 + x1*t through 5 points, one gross outlier, x1 <= 0.9 */
    static const double A[5][2] = { {1, 0}, {1, 1}, {1, 2}, {1, 3}, {1, 4} };
    static const double b[5]    = { 1, 2, 3, 50, 5 };
    static const double E[1][2] = { {0, 1} };
    static const double f[1]    = { 0.9 };
    static double work[CL1_WORK_LEN(5, 0, 1, 2)];
    static int    iwork[CL1_IWORK_LEN(5, 0, 1, 2)];
    double x[2], error;
    int iterations;
    cl1_result_t r;

    /* unconstrained: the outlier is ignored, x = (1, 1) */
    r = cl1_solve_double(5, 0, 0, 2, &A[0][0], b, NULL, NULL, NULL, NULL,
                         CL1_ROW_MAJOR, 0, 0, x, NULL, &error, &iterations,
                         work, sizeof(work) / sizeof(work[0]),
                         iwork, sizeof(iwork) / sizeof(iwork[0]));
    check(r == CL1_OPT_SOL_FOUND, "solve: optimal solution found");
    check(fabs(x[0] - 1.0) < 1e-12 && fabs(x[1] - 1.0) < 1e-12,
          "solve: row-major line fit ignores the outlier");
    check(fabs(error - 46.0) < 1e-12, "solve: sum of |residuals|");

    /* with the slope limited by E*x <= f */
    r = cl1_solve_double(5, 0, 1, 2, &A[0][0], b, NULL, NULL, &E[0][0], f,
                         CL1_ROW_MAJOR, 0, 0, x, NULL, NULL, NULL,
                         work, sizeof(work) / sizeof(work[0]),
                         iwork, sizeof(iwork) / sizeof(iwork[0]));
    check(r == CL1_OPT_SOL_FOUND, "solve: constrained, optimal");
    check(x[1] <= 0.9 + 1e-12, "solve: inequality is respected");

    /* an unknown layout value (legal to create in C, not in C++) */
    r = cl1_solve_double(5, 0, 0, 2, &A[0][0], b, NULL, NULL, NULL, NULL,
                         (cl1_layout_t)2, 0, 0, x, NULL, NULL, NULL,
                         work, sizeof(work) / sizeof(work[0]),
                         iwork, sizeof(iwork) / sizeof(iwork[0]));
    check(r == CL1_INVALID_ARGUMENT, "solve: unknown layout is rejected");
    r = cl1_solve_double(5, 0, 0, 2, &A[0][0], b, NULL, NULL, NULL, NULL,
                         (cl1_layout_t)-1, 0, 0, x, NULL, NULL, NULL,
                         work, sizeof(work) / sizeof(work[0]),
                         iwork, sizeof(iwork) / sizeof(iwork[0]));
    check(r == CL1_INVALID_ARGUMENT, "solve: negative layout is rejected");
}

int main(void)
{
    printf("cl1norm pure C smoke test\n");
    test_double();
    test_float();
    test_solve_row_major();
    printf("%s\n", failures ? "C smoke test FAILED" : "C smoke test passed");
    return failures ? 1 : 0;
}
