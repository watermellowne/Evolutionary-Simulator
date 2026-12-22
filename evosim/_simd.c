/*
 * Hardware-optimised mutation + selection step for many replicates at once.
 *
 * P is a (K, R) array of doubles: row i holds allele i in every replicate,
 * the last row (K-1) is the wild type. Each replicate is independent, so we
 * process 4 replicates at once in one 256-bit AVX2 register (4 doubles).
 *
 * The scalar and AVX2 versions do exactly the same floating-point operations
 * in the same order for every replicate (no fused multiply-add, sums taken
 * allele by allele), so they give bit-for-bit identical results.
 */
#define PY_SSIZE_T_CLEAN
#include <Python.h>

#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86)
#define EVOSIM_X86 1
#include <immintrin.h>
#if defined(_MSC_VER)
#include <intrin.h>
#endif
#endif

#if defined(__GNUC__) && !defined(__clang__)
#define NO_AUTOVEC __attribute__((optimize("no-tree-vectorize")))
#else
#define NO_AUTOVEC
#endif

/* ---------- plain version: one replicate at a time ---------- */
static NO_AUTOVEC void step_scalar(double *P, Py_ssize_t K, Py_ssize_t R,
                                   Py_ssize_t r0, const double *s,
                                   const double *u, const double *v, double U)
{
    Py_ssize_t wt = K - 1;
    for (Py_ssize_t r = r0; r < R; r++) {
        double p_wt = P[wt * R + r];
        /* mutation */
        double back = 0.0;
        for (Py_ssize_t i = 0; i < wt; i++) {
            double p = P[i * R + r];
            back = back + p * v[i];
            P[i * R + r] = p * (1.0 - v[i]) + p_wt * u[i];
        }
        P[wt * R + r] = p_wt * (1.0 - U) + back;
        /* selection */
        double total = 0.0;
        for (Py_ssize_t i = 0; i < K; i++) {
            double x = P[i * R + r] * (1.0 + s[i]);
            P[i * R + r] = x;
            total = total + x;
        }
        if (total > 0.0) {
            for (Py_ssize_t i = 0; i < K; i++)
                P[i * R + r] = P[i * R + r] / total;
        }
    }
}

#ifdef EVOSIM_X86
/* ---------- AVX2 version: 4 replicates per instruction ---------- */
#if defined(__GNUC__) || defined(__clang__)
__attribute__((target("avx2")))
#endif
static Py_ssize_t step_avx2(double *P, Py_ssize_t K, Py_ssize_t R,
                            const double *s, const double *u,
                            const double *v, double U)
{
    Py_ssize_t wt = K - 1;
    Py_ssize_t r = 0;
    const __m256d one = _mm256_set1_pd(1.0);
    const __m256d zero = _mm256_setzero_pd();
    const __m256d keep_wt = _mm256_set1_pd(1.0 - U);
    for (; r + 4 <= R; r += 4) {
        __m256d p_wt = _mm256_loadu_pd(&P[wt * R + r]);
        /* mutation */
        __m256d back = zero;
        for (Py_ssize_t i = 0; i < wt; i++) {
            __m256d p = _mm256_loadu_pd(&P[i * R + r]);
            __m256d vi = _mm256_set1_pd(v[i]);
            back = _mm256_add_pd(back, _mm256_mul_pd(p, vi));
            __m256d kept = _mm256_mul_pd(p, _mm256_set1_pd(1.0 - v[i]));
            __m256d gained = _mm256_mul_pd(p_wt, _mm256_set1_pd(u[i]));
            _mm256_storeu_pd(&P[i * R + r], _mm256_add_pd(kept, gained));
        }
        _mm256_storeu_pd(&P[wt * R + r],
                         _mm256_add_pd(_mm256_mul_pd(p_wt, keep_wt), back));
        /* selection */
        __m256d total = zero;
        for (Py_ssize_t i = 0; i < K; i++) {
            __m256d x = _mm256_mul_pd(_mm256_loadu_pd(&P[i * R + r]),
                                      _mm256_add_pd(one, _mm256_set1_pd(s[i])));
            _mm256_storeu_pd(&P[i * R + r], x);
            total = _mm256_add_pd(total, x);
        }
        /* lanes whose total is 0 keep their (all-zero) values, as in the scalar code */
        __m256d positive = _mm256_cmp_pd(total, zero, _CMP_GT_OQ);
        __m256d safe_total = _mm256_blendv_pd(one, total, positive);
        for (Py_ssize_t i = 0; i < K; i++) {
            __m256d x = _mm256_loadu_pd(&P[i * R + r]);
            __m256d y = _mm256_div_pd(x, safe_total);
            _mm256_storeu_pd(&P[i * R + r], _mm256_blendv_pd(x, y, positive));
        }
    }
    return r; /* replicates [r, R) are left for the scalar code */
}

static int cpu_has_avx2(void)
{
#if defined(_MSC_VER)
    int info[4];
    __cpuid(info, 0);
    if (info[0] < 7) return 0;
    __cpuid(info, 1);
    int osxsave = (info[2] >> 27) & 1, avx = (info[2] >> 28) & 1;
    if (!osxsave || !avx) return 0;
    if ((_xgetbv(0) & 6) != 6) return 0; /* OS saves the AVX registers */
    __cpuidex(info, 7, 0);
    return (info[1] >> 5) & 1;
#elif defined(__GNUC__) || defined(__clang__)
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2");
#else
    return 0;
#endif
}
#else
static int cpu_has_avx2(void) { return 0; }
#endif

/* ---------- Python interface ---------- */
static int get_buffer(PyObject *obj, Py_buffer *view, int writable, const char *name)
{
    int flags = PyBUF_C_CONTIGUOUS | PyBUF_FORMAT | (writable ? PyBUF_WRITABLE : 0);
    if (PyObject_GetBuffer(obj, view, flags) < 0) return -1;
    if (view->itemsize != 8 || view->format == NULL || strcmp(view->format, "d") != 0) {
        PyErr_Format(PyExc_TypeError, "%s must be a contiguous float64 array", name);
        PyBuffer_Release(view);
        return -1;
    }
    return 0;
}

static PyObject *py_step(PyObject *self, PyObject *args)
{
    PyObject *P_obj, *s_obj, *u_obj, *v_obj;
    int use_avx2;
    if (!PyArg_ParseTuple(args, "OOOOp", &P_obj, &s_obj, &u_obj, &v_obj, &use_avx2))
        return NULL;

    Py_buffer P, s, u, v;
    if (get_buffer(P_obj, &P, 1, "P") < 0) return NULL;
    if (get_buffer(s_obj, &s, 0, "s") < 0) { PyBuffer_Release(&P); return NULL; }
    if (get_buffer(u_obj, &u, 0, "u") < 0) { PyBuffer_Release(&P); PyBuffer_Release(&s); return NULL; }
    if (get_buffer(v_obj, &v, 0, "v") < 0) {
        PyBuffer_Release(&P); PyBuffer_Release(&s); PyBuffer_Release(&u); return NULL;
    }

    PyObject *result = NULL;
    if (P.ndim != 2) {
        PyErr_SetString(PyExc_ValueError, "P must be 2-D (alleles x replicates)");
        goto done;
    }
    Py_ssize_t K = P.shape[0], R = P.shape[1];
    if (K < 1 || s.len / 8 != K || u.len / 8 != K - 1 || v.len / 8 != K - 1) {
        PyErr_SetString(PyExc_ValueError, "need len(s) == K and len(u) == len(v) == K - 1");
        goto done;
    }
    if (use_avx2 && !cpu_has_avx2()) {
        PyErr_SetString(PyExc_RuntimeError, "this CPU does not support AVX2");
        goto done;
    }

    double *Pd = (double *)P.buf;
    const double *sd = (const double *)s.buf, *ud = (const double *)u.buf, *vd = (const double *)v.buf;
    double U = 0.0;
    for (Py_ssize_t i = 0; i < K - 1; i++) U = U + ud[i];

    Py_BEGIN_ALLOW_THREADS
    Py_ssize_t r0 = 0;
#ifdef EVOSIM_X86
    if (use_avx2) r0 = step_avx2(Pd, K, R, sd, ud, vd, U);
#endif
    step_scalar(Pd, K, R, r0, sd, ud, vd, U);
    Py_END_ALLOW_THREADS

    Py_INCREF(Py_None);
    result = Py_None;
done:
    PyBuffer_Release(&P); PyBuffer_Release(&s); PyBuffer_Release(&u); PyBuffer_Release(&v);
    return result;
}

static PyObject *py_has_avx2(PyObject *self, PyObject *noargs)
{
    return PyBool_FromLong(cpu_has_avx2());
}

static PyMethodDef methods[] = {
    {"step", py_step, METH_VARARGS,
     "step(P, s, u, v, use_avx2): mutation then selection, in place, on P (alleles x replicates)."},
    {"has_avx2", py_has_avx2, METH_NOARGS, "True if this CPU and OS support AVX2."},
    {NULL, NULL, 0, NULL}};

static struct PyModuleDef module = {PyModuleDef_HEAD_INIT, "_simd", NULL, -1, methods};

PyMODINIT_FUNC PyInit__simd(void) { return PyModule_Create(&module); }
