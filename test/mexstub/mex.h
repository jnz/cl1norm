/**
 * @file mex.h
 *
 * Minimal stub of the MATLAB MEX API -- just enough of it to type check the
 * mexFunction() glue in src/cl1norm.cpp without having MATLAB installed.
 *
 * This is NOT an implementation. It exists so that `make mexcheck` compiles
 * the `#ifdef MATLAB_MEX_FILE` half of cl1norm.cpp, which the normal test
 * build never sees. Without it a change to the internal cl1() signature can
 * silently break the mex build, and nothing notices until someone runs `mex`
 * in MATLAB.
 *
 * Only the declarations that cl1norm.cpp actually uses are here. If the glue
 * starts using more of the MEX API, add it below.
 */

#ifndef CL1NORM_TEST_MEX_STUB_H
#define CL1NORM_TEST_MEX_STUB_H

#include <stddef.h>

typedef struct mxArray_tag mxArray;

#define mxREAL 0

#ifdef __cplusplus
extern "C" {
#endif

mxArray *mxCreateDoubleMatrix(size_t rows, size_t cols, int complexity);
void     mxDestroyArray(mxArray *a);
double  *mxGetPr(const mxArray *a);
size_t   mxGetM(const mxArray *a);
size_t   mxGetN(const mxArray *a);
int      mxIsComplex(const mxArray *a);
int      mxIsDouble(const mxArray *a);
void    *mxMalloc(size_t n);
void     mxFree(void *p);
void     mexErrMsgIdAndTxt(const char *id, const char *fmt, ...);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* CL1NORM_TEST_MEX_STUB_H */
