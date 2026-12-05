#include <stdio.h>
#include "cl1norm.h"

#define K 8 /* observations */
#define N 2 /* unknowns: offset and slope */

int main(void)
{
    /* fit y = x0 + x1*t, the 5th measurement is an outlier */
    const double A[K][N] = { {1, 0}, {1, 1}, {1, 2}, {1, 3},
                             {1, 4}, {1, 5}, {1, 6}, {1, 7} };
    const double b[K]    = { 1.0, 1.5, 2.0, 2.5, 9.0, 3.5, 4.0, 4.5 };

    static double work[CL1_WORK_LEN(K, 0, 0, N)];
    static int    iwork[CL1_IWORK_LEN(K, 0, 0, N)];
    double x[N], res[K], error;
    int iter;

    cl1_result_t r = cl1_solve_double(K, 0, 0, N, &A[0][0], b,
                                      NULL, NULL, NULL, NULL, CL1_ROW_MAJOR,
                                      0, 0, x, res, &error, &iter,
                                      work, CL1_WORK_LEN(K, 0, 0, N),
                                      iwork, CL1_IWORK_LEN(K, 0, 0, N));
    if (r != CL1_OPT_SOL_FOUND)
    {
        printf("cl1_solve_double failed: %d\n", (int)r);
        return 1;
    }
    printf("x = [%g, %g], sum |res| = %g, %d iterations\n",
           x[0], x[1], error, iter);
    printf("residual of the outlier: %g\n", res[4]);
    return 0;
}
