/**
 * @file cl1_typed.h
 *
 * Thin type dispatch layer so that a test scenario can be written once and
 * then run against both the float and the double instantiation of cl1norm.
 */

#ifndef CL1_TYPED_H
#define CL1_TYPED_H

#include "cl1norm.h"

template <typename T>
struct Cl1Solver;

template <>
struct Cl1Solver<double>
{
    typedef Eigen::MatrixXd Mat;
    typedef Eigen::VectorXd Vec;

    static const char* name(void) { return "double"; }

    /* tolerance used by the tests when comparing results */
    static double check_tol(void) { return 1e-9; }

    /* tolerance handed to the solver itself */
    static double solver_tol(void) { return 1e-9; }

    static cl1_result_t solve(const Mat& A, const Vec& B, Vec& X,
                              const Mat* C = NULL, const Vec* D = NULL,
                              const Mat* E = NULL, const Vec* F = NULL,
                              double tolerance = 0, int maxiter = 0,
                              Vec* residuals = NULL)
    {
        return cl1_double(A, B, X, C, D, E, F, tolerance, maxiter, residuals);
    }

    static void cl1_c(const int *k, const int *l, const int *m, const int *n,
                      const int *klmd, const int *klm2d, const int *nklmd,
                      const int *n2d, double *q, int *kode, const double *toler,
                      int *iter, double *x, double *res, double *error,
                      double *cu, int *iu, int *s)
    {
        cl1_c_double(k, l, m, n, klmd, klm2d, nklmd, n2d, q, kode, toler,
                     iter, x, res, error, cu, iu, s);
    }
};

template <>
struct Cl1Solver<float>
{
    typedef Eigen::MatrixXf Mat;
    typedef Eigen::VectorXf Vec;

    static const char* name(void) { return "float"; }

    static double check_tol(void) { return 1e-4; }

    static double solver_tol(void) { return 1e-5; }

    static cl1_result_t solve(const Mat& A, const Vec& B, Vec& X,
                              const Mat* C = NULL, const Vec* D = NULL,
                              const Mat* E = NULL, const Vec* F = NULL,
                              float tolerance = 0, int maxiter = 0,
                              Vec* residuals = NULL)
    {
        return cl1_float(A, B, X, C, D, E, F, tolerance, maxiter, residuals);
    }

    static void cl1_c(const int *k, const int *l, const int *m, const int *n,
                      const int *klmd, const int *klm2d, const int *nklmd,
                      const int *n2d, float *q, int *kode, const float *toler,
                      int *iter, float *x, float *res, float *error,
                      float *cu, int *iu, int *s)
    {
        cl1_c_float(k, l, m, n, klmd, klm2d, nklmd, n2d, q, kode, toler,
                    iter, x, res, error, cu, iu, s);
    }
};

/**
 * Registers the same scenario twice, once for float and once for double:
 *
 *     TEST_TYPED(my_scenario) { ... uses T, Mat, Vec, TOL ... }
 */
#define TEST_TYPED(name)                                                      \
    template <typename T> static void name##_impl(void);                      \
    TEST(name##_double) { name##_impl<double>(); }                            \
    TEST(name##_float)  { name##_impl<float>(); }                             \
    template <typename T> static void name##_impl(void)

/* shorthands available inside a TEST_TYPED body */
#define TYPED_MAT typename Cl1Solver<T>::Mat
#define TYPED_VEC typename Cl1Solver<T>::Vec
#define TYPED_TOL (Cl1Solver<T>::check_tol())
#define TYPED_SOLVER_TOL ((T)Cl1Solver<T>::solver_tol())

#endif /* CL1_TYPED_H */
