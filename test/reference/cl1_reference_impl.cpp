/**
 * @file cl1_reference_impl.cpp
 *
 * VERBATIM COPY of the f2c translated cl1() from src/cl1norm.cpp as of commit
 * fa97397, kept only as a differential test oracle.
 *
 * DO NOT EDIT AND DO NOT "CLEAN UP". Its whole purpose is to be the frozen
 * pre-refactoring behaviour that test_differential.cpp compares the current
 * implementation against, bit for bit. It is compiled into the test binary
 * only and is not part of the library.
 *
 * It was produced mechanically from src/cl1norm.cpp (the DBGCHECK helper, the
 * MAT() macro and the cl1() template, copied unchanged), so it is the
 * behaviour of that file at the commit named above, not a re-typing of it.
 *
 * The one deliberate change since: the type of the accumulator `sum`, which
 * was a hard coded double, is the template parameter `acc`. It defaults to
 * double, so cl1_reference_double() and cl1_reference_float() compile to
 * exactly the code they always were. cl1_reference_float_float_acc() is the
 * oracle for the float solver's default float accumulator (see
 * CL1_FLOAT_DOUBLE_ACCUMULATOR in src/cl1norm.c).
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

namespace cl1_reference {

/* helper function to make sure the array access is not out of bound */
#ifdef NDEBUG
#define DBGCHECK(row, col, rows_total, cols_total, line) (0)
#else
static int DBGCHECK(int row, int col, int rows_total, int cols_total, int line)
{
    row--; col--;
    if (row >= rows_total || col >= cols_total || row < 0 || col < 0)
    {
        printf("Error in line %i: row %i col %i\n", line, row, col);
#ifdef MATLAB_MEX_FILE
        mexErrMsgIdAndTxt("JanZwiener:cl1norm:dimension",
                          "cl1norm internal error.");
#endif
    }
    return 0; /* always return 0 to be transparent to the MAT() macro */
}
#endif

/* helper macro for MATRIX access. This is using column-major access
 * for the MEX interface (MATLAB has Fortran roots).
 * The index is not zero-based! So it can be directly used in the
 * Fortran code.
 * Eigen is also using column-major access. But if you need row-major,
 * there is a macro for that too (see below).
 * DBGCHECK is here to make sure we don't mess something up.
 * DBGCHECK is only active if NDEBUG is not defined. */
#define MAT(M, row, column, rows_total, cols_total) \
    M[(((row)-1) + ((column)-1)*(rows_total)) + \
    DBGCHECK(row, column, rows_total, cols_total, __LINE__)] /* column-major */

template <typename real, typename acc = double>
static void cl1(const int *k, const int *l, const int *m,
                const int *n, const int *klmd, const int *klm2d,
                const int *nklmd, const int *n2d, real *q,
                int *kode, const real *toler, int *iter, real *x,
                real *res, real *error, real *cu, int *iu, int *s)
{
    int i, j;
    real z__;
    int n1, n2, ia, ii, kk, in, nk, js;
    real sn, zu, zv;
    int nk1, klm, jmn, nkl, jpn;
    real cuv;
    acc sum;
    int klm1, klm2, nkl1, iimn, nklm;
    real xmin, xmax;
    int iout, iineg, maxit;
    real pivot;
    int iphase, kforce;
    real tpivot;
    const int qrows = *klm2d;
    const int qcols = *n2d;

    /* INITIALIZATION. */
    maxit = *iter;
    n1 = *n + 1;
    n2 = *n + 2;
    nk = *n + *k;
    nk1 = nk + 1;
    nkl = nk + *l;
    nkl1 = nkl + 1;
    klm = *k + *l + *m;
    klm1 = klm + 1;
    klm2 = klm + 2;
    nklm = *n + klm;
    kforce = 1;
    *iter = 0;
    js = 1;
    ia = 0;
    /* SET UP LABELS IN Q. */
    for (j = 1; j <= *n; ++j) {
        MAT(q, klm2, j, qrows, qcols) = (real)j;
    }
    for (i = 1; i <= klm; ++i) {
        MAT(q, i, n2, qrows, qcols) = (real)(*n + i);
        if (MAT(q, i, n1, qrows, qcols) >= 0.0) {
            goto L30;
        }
        for (j = 1; j <= n2; ++j) {
            MAT(q, i, j, qrows, qcols) = -MAT(q, i, j, qrows, qcols);
        }
    L30:
        ;
    }
    /* SET UP PHASE 1 COSTS. */
    iphase = 2;
    for (j = 1; j <= nklm; ++j) {
        MAT(cu, 1, j, 2, *nklmd) = (real)0.0;
        MAT(cu, 2, j, 2, *nklmd) = (real)0.0;
        MAT(iu, 1, j, 2, *nklmd) = 0;
        MAT(iu, 2, j, 2, *nklmd) = 0;
    }
    if (*l == 0) {
        goto L60;
    }
    for (j = nk1; j <= nkl; ++j) {
        MAT(cu, 1, j, 2, *nklmd) = (real)1.0;
        MAT(cu, 2, j, 2, *nklmd) = (real)1.0;
        MAT(iu, 1, j, 2, *nklmd) = 1;
        MAT(iu, 2, j, 2, *nklmd) = 1;
    }
    iphase = 1;
L60:
    if (*m == 0) {
        goto L80;
    }
    for (j = nkl1; j <= nklm; ++j) {
        MAT(cu, 2, j, 2, *nklmd) = (real)1.0;
        MAT(iu, 2, j, 2, *nklmd) = 1;
        jmn = j - *n;
        if (MAT(q, jmn, n2, qrows, qcols) < 0) {
            iphase = 1;
        }
        /* L70: */
    }
L80:
    if (*kode == 0) {
        goto L150;
    }
    for (j = 1; j <= *n; ++j) {
        if (x[j-1] < 0.0) {
            goto L90;
        }
        else if (x[j-1] == 0) {
            goto L110;
        }
        else {
            goto L100;
        }
    L90:
        MAT(cu, 1, j, 2, *nklmd) = (real)1.0;
        MAT(iu, 1, j, 2, *nklmd) = 1;
        goto L110;
    L100:
        MAT(cu, 2, j, 2, *nklmd) = (real)1.0;
        MAT(iu, 2, j, 2, *nklmd) = 1;
    L110:
        ;
    }
    for (j = 1; j <= *k; ++j) {
        jpn = j + *n;
        if (res[j-1] < 0) {
            goto L120;
        }
        else if (res[j-1] == 0) {
            goto L140;
        }
        else {
            goto L130;
        }
    L120:
        MAT(cu, 1, jpn, 2, *nklmd) = (real)1.0;
        MAT(iu, 1, jpn, 2, *nklmd) = 1;
        if (MAT(q, j, n2, qrows, qcols) > 0) {
            iphase = 1;
        }
        goto L140;
    L130:
        MAT(cu, 2, jpn, 2, *nklmd) = (real)1.0;
        MAT(iu, 2, jpn, 2, *nklmd) = 1;
        if (MAT(q, j, n2, qrows, qcols) < 0) {
            iphase = 1;
        }
    L140:
        ;
    }
L150:
    if (iphase == 2) {
        goto L500;
    }
    /* COMPUTE THE MARGINAL COSTS. */
L160:
    for (j = js; j <= n1; ++j) {
        sum = 0;
        for (i = 1; i <= klm; ++i) {
            ii = (int)MAT(q, i, n2, qrows, qcols);
            if (ii < 0) {
                goto L170;
            }
            z__ = MAT(cu, 1, ii, 2, *nklmd);
            goto L180;
        L170:
            iineg = -ii;
            z__ = MAT(cu, 2, iineg, 2, *nklmd);
        L180:
            sum += (acc)MAT(q, i, j, qrows, qcols) * (acc)z__;
        }
        MAT(q, klm1, j, qrows, qcols) = (real)sum;
    }
    for (j = js; j <= *n; ++j) {
        ii = (int)MAT(q, klm2, j, qrows, qcols);
        if (ii < 0) {
            goto L210;
        }
        z__ = MAT(cu, 1, ii, 2, *nklmd);
        goto L220;
    L210:
        iineg = -ii;
        z__ = MAT(cu, 2, iineg, 2, *nklmd);
    L220:
        MAT(q, klm1, j, qrows, qcols) -= z__;
    }
    /* DETERMINE THE VECTOR TO ENTER THE BASIS. */
L240:
    xmax = 0.0;
    if (js > *n) {
        goto L490;
    }
    for (j = js; j <= *n; ++j) {
        zu = MAT(q, klm1, j, qrows, qcols);
        ii = (int)MAT(q, klm2, j, qrows, qcols);
        if (ii > 0) {
            goto L250;
        }
        ii = -ii;
        zv = zu;
        zu = -zu - MAT(cu, 1, ii, 2, *nklmd) - MAT(cu, 2, ii, 2, *nklmd);
        goto L260;
    L250:
        zv = -zu - MAT(cu, 1, ii, 2, *nklmd) - MAT(cu, 2, ii, 2, *nklmd);
    L260:
        if (kforce == 1 && ii > *n) {
            goto L280;
        }
        if (MAT(iu, 1, ii, 2, *nklmd) == 1) {
            goto L270;
        }
        if (zu <= xmax) {
            goto L270;
        }
        xmax = zu;
        in = j;
    L270:
        if (MAT(iu, 2, ii, 2, *nklmd) == 1) {
            goto L280;
        }
        if (zv <= xmax) {
            goto L280;
        }
        xmax = zv;
        in = j;
    L280:
        ;
    }
    if (xmax <= *toler) {
        goto L490;
    }
    if (MAT(q, klm1, in, qrows, qcols) == xmax) {
        goto L300;
    }
    for (i = 1; i <= klm2; ++i) {
        MAT(q, i, in, qrows, qcols) *= (real)(-1.0);
    }
    MAT(q, klm1, in, qrows, qcols) = xmax;
    /* DETERMINE THE VECTOR TO LEAVE THE BASIS. */
L300:
    if (iphase == 1 || ia == 0) {
        goto L330;
    }
    xmax = 0.0;
    for (i = 1; i <= ia; ++i) {
        z__ = fabs(MAT(q, i, in, qrows, qcols));
        if (z__ <= xmax) {
            goto L310;
        }
        xmax = z__;
        iout = i;
    L310:
        ;
    }
    if (xmax <= *toler) {
        goto L330;
    }
    for (j = 1; j <= n2; ++j) {
        z__ = MAT(q, ia, j, qrows, qcols);
        MAT(q, ia, j, qrows, qcols) = MAT(q, iout, j, qrows, qcols);
        MAT(q, iout, j, qrows, qcols) = z__;
    }
    iout = ia;
    --ia;
    pivot = MAT(q, iout, in, qrows, qcols);
    goto L420;
L330:
    kk = 0;
    for (i = 1; i <= klm; ++i) {
        z__ = MAT(q, i, in, qrows, qcols);
        if (z__ <= *toler) {
            goto L340;
        }
        ++kk;
        res[kk-1] = MAT(q, i, n1, qrows, qcols) / z__;
        s[kk-1] = i;
    L340:
        ;
    }
L350:
    if (kk > 0) {
        goto L360;
    }
    *kode = 2;
    goto L590;
L360:
    xmin = res[0];
    iout = s[0];
    j = 1;
    if (kk == 1) {
        goto L380;
    }
    for (i = 2; i <= kk; ++i) {
        if (res[i-1] >= xmin) {
            goto L370;
        }
        j = i;
        xmin = res[i-1];
        iout = s[i-1];
    L370:
        ;
    }
    res[j-1] = res[kk-1];
    s[j-1] = s[kk-1];
L380:
    --kk;
    pivot = MAT(q, iout, in, qrows, qcols);
    ii = (int)MAT(q, iout, n2, qrows, qcols);
    if (iphase == 1) {
        goto L400;
    }
    if (ii < 0) {
        goto L390;
    }
    if (MAT(iu, 2, ii, 2, *nklmd) == 1) {
        goto L420;
    }
    goto L400;
L390:
    iineg = -ii;
    if (MAT(iu, 1, iineg, 2, *nklmd) == 1) {
        goto L420;
    }
L400:
    ii = abs(ii);
    cuv = MAT(cu, 1, ii, 2, *nklmd) + MAT(cu, 2, ii, 2, *nklmd);
    if (MAT(q, klm1, in, qrows, qcols) - pivot * cuv <= *toler) {
        goto L420;
    }
    /* BYPASS INTERMEDIATE VERTICES. */
    for (j = js; j <= n1; ++j) {
        z__ = MAT(q, iout, j, qrows, qcols);
        MAT(q, klm1, j, qrows, qcols) -= z__ * cuv;
        MAT(q, iout, j, qrows, qcols) = -z__;
        /* L410: */
    }
    MAT(q, iout, n2, qrows, qcols) *= (real)(-1.0);
    goto L350;
    /* GAUSS-JORDAN ELIMINATION. */
L420:
    if (*iter < maxit) {
        goto L430;
    }
    *kode = 3;
    goto L590;
L430:
    ++(*iter);
    for (j = js; j <= n1; ++j) {
        if (j != in) {
            MAT(q, iout, j, qrows, qcols) /= pivot;
        }
    }
    for (j = js; j <= n1; ++j) {
        if (j == in) {
            goto L460;
        }
        z__ = -MAT(q, iout, j, qrows, qcols);
        for (i = 1; i <= klm1; ++i) {
            if (i != iout) {
                MAT(q, i, j, qrows, qcols) += z__ * MAT(q, i, in, qrows, qcols);
            }
        }
    L460:
        ;
    }
    tpivot = -pivot;
    for (i = 1; i <= klm1; ++i) {
        if (i != iout) {
            MAT(q, i, in, qrows, qcols) /= tpivot;
        }
    }
    MAT(q, iout, in, qrows, qcols) = (real)(1.0) / pivot;
    z__ = MAT(q, iout, n2, qrows, qcols);
    MAT(q, iout, n2, qrows, qcols) = MAT(q, klm2, in, qrows, qcols);
    MAT(q, klm2, in, qrows, qcols) = z__;
    ii = (int)fabs(z__);
    if (MAT(iu, 1, ii, 2, *nklmd) == 0 || MAT(iu, 2, ii, 2, *nklmd) == 0) {
        goto L240;
    }
    for (i = 1; i <= klm2; ++i) {
        z__ = MAT(q, i, in, qrows, qcols);
        MAT(q, i, in, qrows, qcols) = MAT(q, i, js, qrows, qcols);
        MAT(q, i, js, qrows, qcols) = z__;
    }
    ++js;
    goto L240;
    /* TEST FOR OPTIMALITY. */
L490:
    if (kforce == 0) {
        goto L580;
    }
    if (iphase == 1 && MAT(q, klm1, n1, qrows, qcols) <= *toler) {
        goto L500;
    }
    kforce = 0;
    goto L240;
    /* SET UP PHASE 2 COSTS. */
L500:
    iphase = 2;
    for (j = 1; j <= nklm; ++j) {
        MAT(cu, 1, j, 2, *nklmd) = 0;
        MAT(cu, 2, j, 2, *nklmd) = 0;
    }
    for (j = n1; j <= nk; ++j) {
        MAT(cu, 1, j, 2, *nklmd) = (real)1.0;
        MAT(cu, 2, j, 2, *nklmd) = (real)1.0;
    }
    for (i = 1; i <= klm; ++i) {
        ii = (int)MAT(q, i, n2, qrows, *nklmd);
        if (ii > 0) {
            goto L530;
        }
        ii = -ii;
        if (MAT(iu, 2, ii, 2, *nklmd) == 0) {
            goto L560;
        }
        MAT(cu, 2, ii, 2, *nklmd) = 0;
        goto L540;
    L530:
        if (MAT(iu, 1, ii, 2, *nklmd) == 0) {
            goto L560;
        }
        MAT(cu, 1, ii, 2, *nklmd) = 0;
    L540:
        ++ia;
        for (j = 1; j <= n2; ++j) {
            z__ = MAT(q, ia, j, qrows, qcols);
            MAT(q, ia, j, qrows, qcols) = MAT(q, i, j, qrows, qcols);
            MAT(q, i, j, qrows, qcols) = z__;
        }
    L560:
        ;
    }
    goto L160;
L570:
    if (MAT(q, klm1, n1, qrows, qcols) <= *toler) {
        goto L500;
    }
    *kode = 1;
    goto L590;
L580:
    if (iphase == 1) {
        goto L570;
    }
    /* PREPARE OUTPUT. */
    *kode = 0;
L590:
    sum = 0.;
    for (j = 1; j <= *n; ++j) {
        x[j-1] = 0;
    }
    for (i = 1; i <= klm; ++i) {
        res[i-1] = 0;
    }
    for (i = 1; i <= klm; ++i) {
        ii = (int)MAT(q, i, n2, qrows, qcols);
        sn = 1.0;
        if (ii > 0) {
            goto L620;
        }
        ii = -ii;
        sn = (real)(-1.0);
    L620:
        if (ii > *n) {
            goto L630;
        }
        x[ii-1] = sn * MAT(q, i, n1, qrows, qcols);
        goto L640;
    L630:
        iimn = ii - *n;
        res[iimn-1] = sn * MAT(q, i, n1, qrows, qcols);
        if (ii >= n1 && ii <= nk) {
            sum += (acc)MAT(q, i, n1, qrows, qcols);
        }
    L640:
        ;
    }
    *error = (real)sum;
}


} /* namespace cl1_reference */

void cl1_reference_double(const int *k, const int *l, const int *m,
                          const int *n, const int *klmd, const int *klm2d,
                          const int *nklmd, const int *n2d, double *q,
                          int *kode, const double *toler, int *iter, double *x,
                          double *res, double *error, double *cu, int *iu,
                          int *s)
{
    cl1_reference::cl1<double>(k, l, m, n, klmd, klm2d, nklmd, n2d, q, kode,
                               toler, iter, x, res, error, cu, iu, s);
}

void cl1_reference_float(const int *k, const int *l, const int *m,
                         const int *n, const int *klmd, const int *klm2d,
                         const int *nklmd, const int *n2d, float *q,
                         int *kode, const float *toler, int *iter, float *x,
                         float *res, float *error, float *cu, int *iu, int *s)
{
    cl1_reference::cl1<float>(k, l, m, n, klmd, klm2d, nklmd, n2d, q, kode,
                              toler, iter, x, res, error, cu, iu, s);
}

void cl1_reference_float_float_acc(const int *k, const int *l, const int *m,
                                   const int *n, const int *klmd,
                                   const int *klm2d, const int *nklmd,
                                   const int *n2d, float *q, int *kode,
                                   const float *toler, int *iter, float *x,
                                   float *res, float *error, float *cu,
                                   int *iu, int *s)
{
    cl1_reference::cl1<float, float>(k, l, m, n, klmd, klm2d, nklmd, n2d, q,
                                     kode, toler, iter, x, res, error, cu, iu,
                                     s);
}
