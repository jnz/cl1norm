/**
 * @file cl1norm_eigen.cpp
 *
 * C++ interface for the Eigen math library (see cl1norm_eigen.h).
 *
 * Nothing numerical happens here: the dimensions are checked, the workspace
 * is allocated, and cl1_solve_double() / cl1_solve_float() of the C core do
 * the rest. Eigen matrices are column-major, so they are passed as they are.
 */

#include "cl1norm_eigen.h"

#include <vector>

using namespace Eigen;

/* type dispatch to the C core */
static inline cl1_result_t cl1_solve(int k, int l, int m, int n,
                                     const double *A, const double *b,
                                     const double *C, const double *d,
                                     const double *E, const double *f,
                                     double tolerance, int max_iter,
                                     double *x, double *res,
                                     double *work, size_t work_len,
                                     int *iwork, size_t iwork_len)
{
    return cl1_solve_double(k, l, m, n, A, b, C, d, E, f, CL1_COL_MAJOR,
                            tolerance, max_iter, x, res, NULL, NULL,
                            work, work_len, iwork, iwork_len);
}

static inline cl1_result_t cl1_solve(int k, int l, int m, int n,
                                     const float *A, const float *b,
                                     const float *C, const float *d,
                                     const float *E, const float *f,
                                     float tolerance, int max_iter,
                                     float *x, float *res,
                                     float *work, size_t work_len,
                                     int *iwork, size_t iwork_len)
{
    return cl1_solve_float(k, l, m, n, A, b, C, d, E, f, CL1_COL_MAJOR,
                           tolerance, max_iter, x, res, NULL, NULL,
                           work, work_len, iwork, iwork_len);
}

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
    /* C/D and E/F only count in pairs */
    const bool have_cd = (C != NULL && D != NULL);
    const bool have_ef = (E != NULL && F != NULL);

    const int k = (int)A.rows();
    const int n = (int)A.cols();
    const int l = have_cd ? (int)C->rows() : 0;
    const int m = have_ef ? (int)E->rows() : 0;

    if (k < 1 || n < 1 || B.rows() != k)
    {
        return CL1_MATRIX_DIM_INVALID;
    }
    if (have_cd)
    {
        if (C->rows() != D->rows() || C->rows() < 1 ||
            C->cols() != n || D->cols() != 1)
        {
            return CL1_MATRIX_DIM_INVALID;
        }
    }
    if (have_ef)
    {
        if (E->rows() != F->rows() || E->rows() < 1 ||
            E->cols() != n || F->cols() != 1)
        {
            return CL1_MATRIX_DIM_INVALID;
        }
    }

    std::vector<T>   work(CL1_WORK_LEN(k, l, m, n));
    std::vector<int> iwork(CL1_IWORK_LEN(k, l, m, n));

    /* solve into temporaries: X or residuals may be the same object as one
       of the inputs, and resizing it first would destroy that input */
    Matrix<T, Dynamic, 1> x(n);
    Matrix<T, Dynamic, 1> r(k + l + m);

    const cl1_result_t result =
        cl1_solve(k, l, m, n,
                  A.data(), B.data(),
                  have_cd ? C->data() : NULL, have_cd ? D->data() : NULL,
                  have_ef ? E->data() : NULL, have_ef ? F->data() : NULL,
                  tolerance, maxiter, x.data(), r.data(),
                  &work[0], work.size(), &iwork[0], iwork.size());

    if (result > CL1_MAX_ITER)
    {
        /* rejected before solving (only conceivable for sizes beyond
           INT_MAX, the checks above catch everything else) */
        return result;
    }

    if (residuals)
    {
        *residuals = r;
    }
    X = x;

    return result;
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
