/**
 * @file cl1norm_mex.c
 *
 * MATLAB mex gateway for the cl1norm solver.
 *
 * Build in MATLAB (from the repository root) with:
 *      mex -O -output cl1norm src/cl1norm_mex.c src/cl1norm.c
 *
 * MEX Arguments: A, B, C, D, E, F, tol, maxiter
 *  A*X = B
 *  C*X = D
 *  E*X <= F
 *
 * Return value:
 *  X
 *  RESIDUALS (optional)
 *  INFO (optional)
 *
 * tol <= 0 or maxiter <= 0 select the defaults.
 *
 * INFO vector:
 * INFO(1) = return code:
 *                        0- optimal solution found,
 *                        1- no feasible solution to the
 *                           constraints,
 *                        2- calculations terminated
 *                           prematurely due to rounding errors,
 *                        3- maximum number of iterations reached.
 *
 * INFO(2) = minimum sum of absolute values of the residuals.
 * INFO(3) = number of simplex iterations.
 *
 * All the numerics are in cl1norm.c; this file only checks the arguments
 * and converts between mxArrays and cl1_solve_double().
 */

#include "mex.h"
#include "cl1norm.h"

/* The gateway function */
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    const int min_input = 2;
    double toler = CL1_DEFAULT_TOLERANCE;
    int iter = 0; /* max iterations, 0: default 10*(k+l+m) */
    double err; /* minimum sum of residuals */
    int i;

    /* 3 arguments are not valid (if C is given, D is also required). */
    /* 5 arguments are not valid (if E is given, F is also required). */
    if(nrhs < min_input || nrhs == 3 || nrhs == 5) {
        mexErrMsgIdAndTxt(
        "JanZwiener:cl1norm:nrhs",
        "Linear Programming Simplex Solver.\n"
        "Usage: [x, res, info] = cl1norm(A, B, C, D, E, F, tol, maxiter);\n"
        "\n"
        "Input: A, B, C (optional), D (optional),"
        " E (optional), F (optional),\n"
        "tolerance (optional), maxiter (optional).\n"
        "A*x = B, C*x = D, E*x <= F\n"
        "C and D can be empty matrices [] and/or E and F"
        " can be empty matrices [].\n"
        "tolerance: A small positive tolerance. Default: 2e-11.\n"
        "maxiter: Maximum number of iterations for the algorithm.\n"
        "Output: x, residuals (optional), simplexinfo (optional)\n"
        "simplexinfo(1): 0 - optimal solution found. >=1 no solution found.\n"
        "simplexinfo(2): Minimum sum of absolute values of the residuals.\n"
        "simplexinfo(3): Number of simplex iterations.\n"
        "");
    }

    if(nlhs < 1) {
        mexErrMsgIdAndTxt("JanZwiener:cl1norm:nlhs",
                          "One output required.");
    }

    /* make sure the input arguments are real */
    for (i=0;i<nrhs;i++)
    {
        if( !mxIsDouble(prhs[i]) || mxIsComplex(prhs[i]) )
        {
            mexErrMsgIdAndTxt("JanZwiener:cl1norm:notReal",
                              "Input must be real.");
        }
    }

    const mxArray* mA = prhs[0];
    const mxArray* mB = prhs[1];
    const mxArray* mC = (nrhs >= 4) ? prhs[2] : NULL;
    const mxArray* mD = (nrhs >= 4) ? prhs[3] : NULL;
    const mxArray* mE = (nrhs >= 6) ? prhs[4] : NULL;
    const mxArray* mF = (nrhs >= 6) ? prhs[5] : NULL;

    int k = (int)mxGetM(mA);
    int n = (int)mxGetN(mA);
    int l = 0;
    int m = 0;

    if (nrhs >= 4)
    {
        l = (int)mxGetM(mC);
    }
    if (nrhs >= 6)
    {
        m = (int)mxGetM(mE);
    }
    if (nrhs >= 7)
    {
        toler = mxGetPr(prhs[6])[0];
    }
    if (nrhs >= 8)
    {
        iter = (int)mxGetPr(prhs[7])[0];
    }

    const int klmd = k + l + m;

    if (k < 1 || n < 1)
    {
        mexErrMsgIdAndTxt("JanZwiener:cl1norm:dimension",
                          "Matrix A empty.");
    }

    if ((int)mxGetM(mB) != k ||
        (int)mxGetN(mB) != 1)
    {
        mexErrMsgIdAndTxt("JanZwiener:cl1norm:dimension",
                          "B matrix dimension does not match A matrix.");
    }

    if (l > 0)
    {
        if ((int)mxGetN(mC) != n ||
            (int)mxGetM(mD) != l ||
            (int)mxGetN(mD) != 1)
        {
            mexErrMsgIdAndTxt("JanZwiener:cl1norm:dimension",
                              "Input dimension mismatch.");
        }
    }

    if (m > 0)
    {
        if ((int)mxGetN(mE) != n ||
            (int)mxGetM(mF) != m)
        {
            mexErrMsgIdAndTxt("JanZwiener:cl1norm:dimension",
                              "Input dimension mismatch.");
        }
    }

    /* prepare output data and workspace */
    mxArray* mX      = mxCreateDoubleMatrix(n,     1,     mxREAL);
    mxArray* mRES    = mxCreateDoubleMatrix(klmd,  1,     mxREAL);
    const size_t work_len  = CL1_WORK_LEN(k, l, m, n);
    const size_t iwork_len = CL1_IWORK_LEN(k, l, m, n);
    double* work     = (double*)mxMalloc(work_len * sizeof(double));
    int* iwork       = (int*)mxMalloc(iwork_len * sizeof(int));

    /* actual calculation. MATLAB matrices are column-major, which is what
       cl1_solve_double() expects with CL1_COL_MAJOR, so no copy is needed
       here. A tolerance or iteration limit <= 0 selects the default. */
    const cl1_result_t kode = cl1_solve_double(
        k, l, m, n,
        mxGetPr(mA), mxGetPr(mB),
        (l > 0) ? mxGetPr(mC) : NULL, (l > 0) ? mxGetPr(mD) : NULL,
        (m > 0) ? mxGetPr(mE) : NULL, (m > 0) ? mxGetPr(mF) : NULL,
        CL1_COL_MAJOR, toler, iter,
        mxGetPr(mX), mxGetPr(mRES), &err, &iter,
        work, work_len, iwork, iwork_len);

    mxFree(work);
    mxFree(iwork);

    if (kode > CL1_MAX_ITER)
    {
        /* the checks above should have caught this */
        mxDestroyArray(mX);
        mxDestroyArray(mRES);
        mexErrMsgIdAndTxt("JanZwiener:cl1norm:internal",
                          "cl1norm internal error (invalid arguments).");
    }

    plhs[0] = mX;

    /* return residuals? */
    if (nlhs > 1)
    {
        plhs[1] = mRES;
    }
    else
    {
        mxDestroyArray(mRES);
    }

    /* return dbg info? */
    if (nlhs > 2)
    {
        mxArray* mSIMPLEXINFO = mxCreateDoubleMatrix(3, 1, mxREAL);
        double* ASIMPLEXINFO  = mxGetPr(mSIMPLEXINFO);
        ASIMPLEXINFO[0] = (double)kode;
        ASIMPLEXINFO[1] = (double)err;
        ASIMPLEXINFO[2] = (double)iter;

        plhs[2] = mSIMPLEXINFO;
    }
}
