#include <iostream>
#include <Eigen/Core>
#include "cl1norm_eigen.h"

int main()
{
    // fit y = x0 + x1*t, the 5th measurement is an outlier
    Eigen::VectorXd t = Eigen::VectorXd::LinSpaced(8, 0.0, 7.0);
    Eigen::MatrixXd A(8, 2);
    A.col(0).setOnes();
    A.col(1) = t;
    Eigen::VectorXd b(8);
    b << 1.0, 1.5, 2.0, 2.5, 9.0, 3.5, 4.0, 4.5;

    // equality constraint C*x = d: the line passes through (t, y) = (0, 1.2)
    Eigen::MatrixXd C(1, 2);
    C << 1, 0;
    Eigen::VectorXd d(1);
    d << 1.2;

    // inequality constraint E*x <= f: slope at most 0.4
    Eigen::MatrixXd E(1, 2);
    E << 0, 1;
    Eigen::VectorXd f(1);
    f << 0.4;

    Eigen::VectorXd x, res;
    cl1_result_t r = cl1_double(A, b, x, &C, &d, &E, &f,
                                0, 0, &res); // default tolerance and maxiter
    if (r != CL1_OPT_SOL_FOUND)
    {
        std::cerr << "cl1_double failed: " << r << "\n";
        return 1;
    }
    std::cout << "x = " << x.transpose() << "\n";
    std::cout << "residuals b - A*x: " << res.head(8).transpose() << "\n";
    return 0;
}
