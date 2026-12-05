/*
 * _cl1norm -- CPython extension module of the cl1norm Python package.
 *
 * Only a bridge to cl1_solve_double() / cl1_solve_float(): the package's
 * __init__.py checks and converts the inputs with numpy and allocates x and
 * res, this module allocates the workspace, releases the GIL and solves.
 *
 * Built against the stable ABI (Py_LIMITED_API, set by setup.py), so one
 * wheel per platform serves every CPython from 3.11 on. The buffer protocol
 * is the reason for 3.11: it joined the limited API there. No numpy headers
 * are needed, numpy arrays are read and written through that protocol.
 *
 * Python signature (all arrays C-contiguous, float64 or float32 throughout):
 *
 *   solve(k, l, m, n, A, b, C, d, E, f, tol, maxiter, x, res, single)
 *       -> (status, error, iterations)
 *
 *   C, d may be None if l == 0, E, f may be None if m == 0.
 */

#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include <string.h> /* memset */

#include "cl1norm.h"

#define NBUF 8 /* A, b, C, d, E, f, x, res */

typedef struct
{
    Py_buffer view[NBUF];
    int       held[NBUF];
} buffers_t;

static void release_all(buffers_t *bufs)
{
    int i;
    for (i = 0; i < NBUF; i++)
    {
        if (bufs->held[i])
        {
            PyBuffer_Release(&bufs->view[i]);
            bufs->held[i] = 0;
        }
    }
}

/* Gets a C-contiguous buffer of exactly `count` items of `itemsize` bytes.
   count == 0 accepts None (the optional C, d, E, f). */
static int get_buffer(buffers_t *bufs, int i, PyObject *obj, const char *name,
                      Py_ssize_t count, Py_ssize_t itemsize, int writable)
{
    int flags = PyBUF_C_CONTIGUOUS;
    if (writable)
    {
        flags |= PyBUF_WRITABLE;
    }
    if (obj == Py_None)
    {
        if (count == 0)
        {
            return 0;
        }
        PyErr_Format(PyExc_ValueError, "%s must not be None", name);
        return -1;
    }
    if (PyObject_GetBuffer(obj, &bufs->view[i], flags) < 0)
    {
        return -1;
    }
    bufs->held[i] = 1;
    if (bufs->view[i].itemsize != itemsize ||
        bufs->view[i].len != count * itemsize)
    {
        PyErr_Format(PyExc_ValueError,
                     "%s: expected %zd items of %zd bytes, got %zd bytes",
                     name, count, itemsize, bufs->view[i].len);
        return -1;
    }
    return 0;
}

static void *buf(const buffers_t *bufs, int i)
{
    return bufs->held[i] ? bufs->view[i].buf : NULL;
}

static PyObject *cl1norm_solve(PyObject *self, PyObject *args)
{
    int k, l, m, n, maxiter, single;
    double tol;
    PyObject *A, *b, *C, *d, *E, *f, *x, *res;
    buffers_t bufs;
    Py_ssize_t itemsize, klm;
    size_t work_len, iwork_len;
    void *work = NULL;
    int *iwork = NULL;
    cl1_result_t status;
    double error = 0.0;
    float error_f = 0.0f;
    int iterations = 0;

    (void)self;
    memset(&bufs, 0, sizeof(bufs));

    if (!PyArg_ParseTuple(args, "iiiiOOOOOOdiOOp:solve", &k, &l, &m, &n,
                          &A, &b, &C, &d, &E, &f, &tol, &maxiter, &x, &res,
                          &single))
    {
        return NULL;
    }
    if (k < 1 || n < 1 || l < 0 || m < 0)
    {
        PyErr_SetString(PyExc_ValueError,
                        "need k >= 1, n >= 1, l >= 0 and m >= 0");
        return NULL;
    }

    itemsize = single ? (Py_ssize_t)sizeof(float) : (Py_ssize_t)sizeof(double);
    klm = (Py_ssize_t)k + l + m;
    if (get_buffer(&bufs, 0, A, "A", (Py_ssize_t)k * n, itemsize, 0) < 0 ||
        get_buffer(&bufs, 1, b, "b", k, itemsize, 0) < 0 ||
        get_buffer(&bufs, 2, C, "C", (Py_ssize_t)l * n, itemsize, 0) < 0 ||
        get_buffer(&bufs, 3, d, "d", l, itemsize, 0) < 0 ||
        get_buffer(&bufs, 4, E, "E", (Py_ssize_t)m * n, itemsize, 0) < 0 ||
        get_buffer(&bufs, 5, f, "f", m, itemsize, 0) < 0 ||
        get_buffer(&bufs, 6, x, "x", n, itemsize, 1) < 0 ||
        get_buffer(&bufs, 7, res, "res", klm, itemsize, 1) < 0)
    {
        release_all(&bufs);
        return NULL;
    }

    work_len = CL1_WORK_LEN(k, l, m, n);
    iwork_len = CL1_IWORK_LEN(k, l, m, n);
    work = PyMem_Malloc(work_len * (size_t)itemsize);
    iwork = (int *)PyMem_Malloc(iwork_len * sizeof(int));
    if (work == NULL || iwork == NULL)
    {
        PyMem_Free(work);
        PyMem_Free(iwork);
        release_all(&bufs);
        return PyErr_NoMemory();
    }

    Py_BEGIN_ALLOW_THREADS
    if (single)
    {
        status = cl1_solve_float(k, l, m, n,
                                 (const float *)buf(&bufs, 0),
                                 (const float *)buf(&bufs, 1),
                                 (const float *)buf(&bufs, 2),
                                 (const float *)buf(&bufs, 3),
                                 (const float *)buf(&bufs, 4),
                                 (const float *)buf(&bufs, 5),
                                 CL1_ROW_MAJOR, (float)tol, maxiter,
                                 (float *)buf(&bufs, 6),
                                 (float *)buf(&bufs, 7),
                                 &error_f, &iterations,
                                 (float *)work, work_len, iwork, iwork_len);
        error = (double)error_f;
    }
    else
    {
        status = cl1_solve_double(k, l, m, n,
                                  (const double *)buf(&bufs, 0),
                                  (const double *)buf(&bufs, 1),
                                  (const double *)buf(&bufs, 2),
                                  (const double *)buf(&bufs, 3),
                                  (const double *)buf(&bufs, 4),
                                  (const double *)buf(&bufs, 5),
                                  CL1_ROW_MAJOR, tol, maxiter,
                                  (double *)buf(&bufs, 6),
                                  (double *)buf(&bufs, 7),
                                  &error, &iterations,
                                  (double *)work, work_len, iwork, iwork_len);
    }
    Py_END_ALLOW_THREADS

    PyMem_Free(work);
    PyMem_Free(iwork);
    release_all(&bufs);

    return Py_BuildValue("idi", (int)status, error, iterations);
}

static PyMethodDef cl1norm_methods[] = {
    {"solve", cl1norm_solve, METH_VARARGS,
     "solve(k, l, m, n, A, b, C, d, E, f, tol, maxiter, x, res, single)"
     " -> (status, error, iterations)\n\n"
     "Internal, use cl1norm.solve()."},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef cl1norm_module = {
    PyModuleDef_HEAD_INIT,
    "_cl1norm",
    "C core of the cl1norm package (internal, use cl1norm.solve()).",
    -1,
    cl1norm_methods,
    NULL, NULL, NULL, NULL
};

PyMODINIT_FUNC PyInit__cl1norm(void)
{
    return PyModule_Create(&cl1norm_module);
}
