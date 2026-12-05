/**
 * @file cl1_reference.h
 *
 * Entry points of the frozen pre-refactoring implementation, used by
 * test_differential.cpp as a bit-exact oracle. Test code only.
 */

#ifndef CL1_REFERENCE_H
#define CL1_REFERENCE_H

void cl1_reference_double(const int *k, const int *l, const int *m,
                          const int *n, const int *klmd, const int *klm2d,
                          const int *nklmd, const int *n2d, double *q,
                          int *kode, const double *toler, int *iter, double *x,
                          double *res, double *error, double *cu, int *iu,
                          int *s);

void cl1_reference_float(const int *k, const int *l, const int *m,
                         const int *n, const int *klmd, const int *klm2d,
                         const int *nklmd, const int *n2d, float *q,
                         int *kode, const float *toler, int *iter, float *x,
                         float *res, float *error, float *cu, int *iu, int *s);

/* the float version with its sums accumulated in float instead of double */
void cl1_reference_float_float_acc(const int *k, const int *l, const int *m,
                                   const int *n, const int *klmd,
                                   const int *klm2d, const int *nklmd,
                                   const int *n2d, float *q, int *kode,
                                   const float *toler, int *iter, float *x,
                                   float *res, float *error, float *cu,
                                   int *iu, int *s);

#endif /* CL1_REFERENCE_H */
