#include <math.h>
#include <stdio.h>
#include "cl1norm.h"

#define K  51     /* points */
#define N  4      /* unknowns: cubic polynomial */
#define NZ (N + 1) /* unknowns of the L1 problem: x and t */

int main(void)
{
    /* approximate exp(z) on [0, 1] by a cubic polynomial: A*x ~ b */
    static double A[K][N], b[K];

    /* L1 problem in [x; t]: minimize |t| subject to
       A*x - t <= b  and  -A*x - t <= -b */
    static const double obj[1][NZ] = { { 0, 0, 0, 0, 1 } };
    static const double zero[1]    = { 0 };
    static double E[2 * K][NZ], f[2 * K];

    static double work[CL1_WORK_LEN(1, 0, 2 * K, NZ)];
    static int    iwork[CL1_IWORK_LEN(1, 0, 2 * K, NZ)];
    double xt[NZ];
    int i, j;

    for (i = 0; i < K; i++)
    {
        const double z = i / (double)(K - 1);
        double p = 1.0;
        for (j = 0; j < N; j++)
        {
            A[i][j] = p;
            p *= z;
        }
        b[i] = exp(z);
    }

    for (i = 0; i < K; i++)
    {
        for (j = 0; j < N; j++)
        {
            E[i][j]     =  A[i][j];
            E[K + i][j] = -A[i][j];
        }
        E[i][N]     = -1.0;
        E[K + i][N] = -1.0;
        f[i]        =  b[i];
        f[K + i]    = -b[i];
    }

    if (cl1_solve_double(1, 0, 2 * K, NZ, &obj[0][0], zero,
                         NULL, NULL, &E[0][0], f, CL1_ROW_MAJOR,
                         0, 0, xt, NULL, NULL, NULL,
                         work, CL1_WORK_LEN(1, 0, 2 * K, NZ),
                         iwork, CL1_IWORK_LEN(1, 0, 2 * K, NZ)) != CL1_OPT_SOL_FOUND)
    {
        printf("cl1_solve_double failed\n");
        return 1;
    }
    printf("p(z) = %.6f + %.6f z + %.6f z^2 + %.6f z^3\n",
           xt[0], xt[1], xt[2], xt[3]);
    printf("max |exp(z) - p(z)| = %.4e\n", xt[N]);
    return 0;
}
