#ifndef CL1NORM_EIGEN_H
#define CL1NORM_EIGEN_H

/*
 * CL1NORM -- C++ interface for the Eigen math library.
 * ====================================================
 *
 * A thin layer on top of the C core: it checks the dimensions, allocates the
 * workspace and calls cl1_solve_float() / cl1_solve_double(). Add
 * cl1norm_eigen.cpp and cl1norm.c to the build.
 *
 * Solves A*x = b in the L1 sense, i.e. minimizes sum(|b - A*x|), optionally
 * subject to C*x = d and E*x <= f. The optional arguments C, D, E, F are
 * passed as pointers and can be NULL (C/D and E/F only count in pairs).
 *
 * tolerance <= 0 selects CL1_DEFAULT_TOLERANCE (double) or
 * CL1_DEFAULT_TOLERANCE_FLOAT (float), maxiter <= 0 selects 10*(k+l+m).
 * residuals, if given, receives [b - A*x ; d - C*x ; f - E*x].
 */

#include "cl1norm.h" /* cl1_result_t and the default tolerances */

/* Only the Core module is required: this interface uses plain dense
   matrices, no decompositions. Include <Eigen/Dense> in your own code if
   you need the solver modules as well. */
#include <Eigen/Core>

cl1_result_t cl1_float(const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>& A,
                       const Eigen::Matrix<float, Eigen::Dynamic, 1>& B,
                       Eigen::Matrix<float, Eigen::Dynamic, 1>& X,
                       const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>* C = NULL,
                       const Eigen::Matrix<float, Eigen::Dynamic, 1>* D = NULL,
                       const Eigen::Matrix<float, Eigen::Dynamic, Eigen::Dynamic>* E = NULL,
                       const Eigen::Matrix<float, Eigen::Dynamic, 1>* F = NULL,
                       float tolerance = 0,
                       int maxiter = 0,
                       Eigen::Matrix<float, Eigen::Dynamic, 1>* residuals = NULL);

cl1_result_t cl1_double(const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>& A,
                        const Eigen::Matrix<double, Eigen::Dynamic, 1>& B,
                        Eigen::Matrix<double, Eigen::Dynamic, 1>& X,
                        const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>* C = NULL,
                        const Eigen::Matrix<double, Eigen::Dynamic, 1>* D = NULL,
                        const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>* E = NULL,
                        const Eigen::Matrix<double, Eigen::Dynamic, 1>* F = NULL,
                        double tolerance = 0,
                        int maxiter = 0,
                        Eigen::Matrix<double, Eigen::Dynamic, 1>* residuals = NULL);

#endif /* CL1NORM_EIGEN_H */
