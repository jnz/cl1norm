/**
 * @file cl1_typed.h
 *
 * Thin type dispatch layer so that a test scenario can be written once and
 * then run against both the float and the double instantiation of cl1norm.
 */

#ifndef CL1_TYPED_H
#define CL1_TYPED_H

#include "cl1norm_eigen.h"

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

    static void cl1_c(int k, int l, int m, int n,
                      int klmd, int klm2d, int nklmd, int n2d,
                      double *q, int *kode, double toler,
                      int *iter, double *x, double *res, double *error,
                      double *cu, int *iu, int *s)
    {
        cl1_c_double(k, l, m, n, klmd, klm2d, nklmd, n2d, q, kode, toler,
                     iter, x, res, error, cu, iu, s);
    }

    static cl1_result_t solve_c(int k, int l, int m, int n,
                                const double *A, const double *b,
                                const double *C, const double *d,
                                const double *E, const double *f,
                                cl1_layout_t layout, double tolerance,
                                int max_iter, double *x, double *res,
                                double *error, int *iterations,
                                double *work, size_t work_len,
                                int *iwork, size_t iwork_len)
    {
        return cl1_solve_double(k, l, m, n, A, b, C, d, E, f, layout, tolerance,
                              max_iter, x, res, error, iterations,
                              work, work_len, iwork, iwork_len);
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

    static void cl1_c(int k, int l, int m, int n,
                      int klmd, int klm2d, int nklmd, int n2d,
                      float *q, int *kode, float toler,
                      int *iter, float *x, float *res, float *error,
                      float *cu, int *iu, int *s)
    {
        cl1_c_float(k, l, m, n, klmd, klm2d, nklmd, n2d, q, kode, toler,
                    iter, x, res, error, cu, iu, s);
    }

    static cl1_result_t solve_c(int k, int l, int m, int n,
                                const float *A, const float *b,
                                const float *C, const float *d,
                                const float *E, const float *f,
                                cl1_layout_t layout, float tolerance,
                                int max_iter, float *x, float *res,
                                float *error, int *iterations,
                                float *work, size_t work_len,
                                int *iwork, size_t iwork_len)
    {
        return cl1_solve_float(k, l, m, n, A, b, C, d, E, f, layout, tolerance,
                              max_iter, x, res, error, iterations,
                              work, work_len, iwork, iwork_len);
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
