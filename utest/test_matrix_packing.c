#include "openblas_utest.h"
#include <cblas.h>
#ifdef __linux__
#include <sys/mman.h>
#include <unistd.h>
#endif

#ifndef NO_CBLAS

#define SYMM_PACKING(CBLAS, TYPE)                                             \
    do {                                                                     \
        TYPE a[64], b[32], c[32] = {0};                                       \
        int i;                                                               \
        for (i = 0; i < 64; ++i) {                                            \
            a[i] = i / 8 == i % 8 ? 2 : 1;                                   \
        }                                                                    \
        for (i = 0; i < 32; ++i) {                                            \
            b[i] = i + 1;                                                    \
        }                                                                    \
        CBLAS(CblasRowMajor, CblasLeft, CblasLower, 8, 4, 1, a, 8, b, 4,       \
              0, c, 4);                                                     \
        for (i = 0; i < 32; ++i) {                                            \
            ASSERT_TRUE(c[i] == i + 1 + 120 + 8 * (i % 4));                   \
        }                                                                    \
    } while (0)

#define TRMM_PACKING(CBLAS, TYPE)                                             \
    do {                                                                     \
        TYPE a[64], b[32], expected[32] = {0};                                \
        int i, j, k;                                                         \
        for (i = 0; i < 64; ++i) {                                            \
            a[i] = i / 8 < i % 8 ? 0 : i / 8 == i % 8 ? 2 : 1;               \
        }                                                                    \
        for (i = 0; i < 32; ++i) {                                            \
            b[i] = i + 1;                                                    \
        }                                                                    \
        for (i = 0; i < 8; ++i) {                                             \
            for (j = 0; j < 4; ++j) {                                        \
                for (k = 0; k <= i; ++k) {                                   \
                    expected[i * 4 + j] += a[i * 8 + k] * b[k * 4 + j];       \
                }                                                            \
            }                                                                \
        }                                                                    \
        CBLAS(CblasRowMajor, CblasLeft, CblasLower, CblasNoTrans, CblasNonUnit, \
              8, 4, 1, a, 8, b, 4);                                         \
        for (i = 0; i < 32; ++i) {                                            \
            ASSERT_TRUE(b[i] == expected[i]);                                 \
        }                                                                    \
    } while (0)

#ifdef BUILD_DOUBLE
CTEST(matrix_packing, dsymm)
{
    SYMM_PACKING(cblas_dsymm, double);
}

CTEST(matrix_packing, dtrmm)
{
    TRMM_PACKING(cblas_dtrmm, double);
}
#endif

#ifdef BUILD_SINGLE
CTEST(matrix_packing, ssymm)
{
    SYMM_PACKING(cblas_ssymm, float);
}

CTEST(matrix_packing, strmm)
{
    TRMM_PACKING(cblas_strmm, float);
}
#endif

/*
 * The right-side TRSM driver packs the rows of B once for the TRSM kernel
 * and for the GEMM kernel of its update, which do not take the same layout
 * on every target (real kernels of ARMV8SVE since #5573). Solve
 * X * op(A) = B for a B that is made from a known X, for the upper, lower
 * and transposed cases. The update only runs when A has more columns than
 * GEMM_Q, which is up to 896 (SGEMM on A64FX), and one thread keeps the rows
 * of B together.
 */
#ifdef USE_OPENMP
#include <omp.h>
#endif

static int mp_one_thread(void)
{
#ifdef USE_OPENMP
    int saved = omp_get_max_threads();
    omp_set_num_threads(1);
#else
    int saved = openblas_get_num_threads();
    openblas_set_num_threads(1);
#endif
    return saved;
}

static void mp_restore_threads(int saved)
{
#ifdef USE_OPENMP
    omp_set_num_threads(saved);
#else
    openblas_set_num_threads(saved);
#endif
}

#define TRSM_RIGHT_PACKING(CBLAS, TYPE, TOL)                                  \
    do {                                                                     \
        const int m = 32, n = 1024;                                          \
        const int saved = mp_one_thread();                                   \
        TYPE *a = (TYPE *)malloc(sizeof(TYPE) * n * n);                       \
        TYPE *b = (TYPE *)malloc(sizeof(TYPE) * m * n);                       \
        TYPE *x = (TYPE *)malloc(sizeof(TYPE) * m * n);                       \
        double err = 0.0;                                                    \
        int c, i, j, k;                                                      \
        ASSERT_TRUE(a != NULL && b != NULL && x != NULL);                     \
        for (c = 0; c < 4; ++c) {                                             \
            const int upper = c & 1, trans = c >> 1;                          \
            for (j = 0; j < n; ++j) {                                         \
                for (i = 0; i < n; ++i) {                                     \
                    a[i + j * n] = i == j ? 2.0 + 0.25 * (i % 5)              \
                                   : (upper ? i < j : i > j)                  \
                                         ? ((i * 7 + j * 13) % 31 - 15) / (8.0 * n) \
                                         : 0.0;                              \
                }                                                            \
            }                                                                \
            for (i = 0; i < m * n; ++i) {                                     \
                x[i] = ((i % m * 5 + i / m * 11) % 29 - 14) / 16.0;           \
            }                                                                \
            for (j = 0; j < n; ++j) {                                         \
                for (i = 0; i < m; ++i) {                                     \
                    double s = 0.0;                                          \
                    for (k = 0; k < n; ++k) {                                 \
                        s += (double)x[i + k * m] *                           \
                             (trans ? a[j + k * n] : a[k + j * n]);           \
                    }                                                        \
                    b[i + j * m] = s;                                        \
                }                                                            \
            }                                                                \
            CBLAS(CblasColMajor, CblasRight, upper ? CblasUpper : CblasLower, \
                  trans ? CblasTrans : CblasNoTrans, CblasNonUnit,            \
                  m, n, 1, a, n, b, m);                                      \
            for (i = 0; i < m * n; ++i) {                                     \
                double e = fabs((double)b[i] - (double)x[i]);                 \
                if (!(e <= err)) err = e;                                     \
            }                                                                \
        }                                                                    \
        free(a);                                                             \
        free(b);                                                             \
        free(x);                                                             \
        mp_restore_threads(saved);                                           \
        ASSERT_TRUE(err < TOL);                                               \
    } while (0)

#ifdef BUILD_DOUBLE
CTEST(matrix_packing, dtrsm_right)
{
    TRSM_RIGHT_PACKING(cblas_dtrsm, double, 1e-12);
}
#endif

#ifdef BUILD_SINGLE
CTEST(matrix_packing, strsm_right)
{
    TRSM_RIGHT_PACKING(cblas_strsm, float, 1e-4);
}
#endif

#if defined(BUILD_SINGLE) && defined(__linux__)
/* A ends at an inaccessible page, so a read past its last element faults. */
CTEST(matrix_packing, sgemm_reads_stay_in_bounds)
{
    const int m = 65, n = 64, k = 64;
    const size_t page = (size_t)sysconf(_SC_PAGESIZE);
    const size_t bytes = sizeof(float) * m * k;
    const size_t body = (bytes + page - 1) / page * page;
    char *map = (char *)mmap(NULL, body + page, PROT_READ | PROT_WRITE,
                             MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    float *a, *b, *c;
    int i, j, q, bad = 0;
    ASSERT_TRUE(map != (char *)MAP_FAILED);
    ASSERT_EQUAL(0, mprotect(map + body, page, PROT_NONE));
    a = (float *)(map + body - bytes);
    b = (float *)malloc(sizeof(float) * n * k);
    c = (float *)malloc(sizeof(float) * m * n);
    ASSERT_TRUE(b != NULL && c != NULL);
    for (i = 0; i < m * k; ++i) {
        a[i] = i % 7 - 3;
    }
    for (i = 0; i < n * k; ++i) {
        b[i] = i % 5 - 2;
    }
    cblas_sgemm(CblasRowMajor, CblasTrans, CblasTrans, m, n, k,
                1, a, m, b, k, 0, c, n);
    for (i = 0; i < m; ++i) {
        for (j = 0; j < n; ++j) {
            float expected = 0;
            for (q = 0; q < k; ++q) {
                expected += a[q * m + i] * b[j * k + q];
            }
            bad += c[i * n + j] != expected;
        }
    }
    munmap(map, body + page);
    free(b);
    free(c);
    ASSERT_EQUAL(0, bad);
}
#endif

#if defined(BUILD_BFLOAT16) && defined(__linux__) && defined(__x86_64__)
static bfloat16 mp_bfloat16(float x)
{
    union { float f; unsigned int u; } v;
    v.f = x;
    return (bfloat16)(v.u >> 16);
}

/* The same for B, with an even k that is no multiple of 32 and an n that is no
 * multiple of 16. */
CTEST(matrix_packing, sbgemm_reads_stay_in_bounds)
{
    const int m = 5, n = 21, k = 38;
    const size_t page = (size_t)sysconf(_SC_PAGESIZE);
    const size_t bytes = sizeof(bfloat16) * n * k;
    const size_t body = (bytes + page - 1) / page * page;
    char *map = (char *)mmap(NULL, body + page, PROT_READ | PROT_WRITE,
                             MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    bfloat16 *a, *b;
    float *c;
    int i, j, q, bad = 0;
    ASSERT_TRUE(map != (char *)MAP_FAILED);
    ASSERT_EQUAL(0, mprotect(map + body, page, PROT_NONE));
    a = (bfloat16 *)malloc(sizeof(bfloat16) * m * k);
    b = (bfloat16 *)(map + body - bytes);
    c = (float *)malloc(sizeof(float) * m * n);
    ASSERT_TRUE(a != NULL && c != NULL);
    for (i = 0; i < m * k; ++i) {
        a[i] = mp_bfloat16(i % 7 - 3);
    }
    for (i = 0; i < n * k; ++i) {
        b[i] = mp_bfloat16(i % 5 - 2);
    }
    cblas_sbgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, m, n, k,
                 1, a, m, b, k, 0, c, m);
    for (j = 0; j < n; ++j) {
        for (i = 0; i < m; ++i) {
            float expected = 0;
            for (q = 0; q < k; ++q) {
                expected += ((q * m + i) % 7 - 3) * ((j * k + q) % 5 - 2);
            }
            bad += c[j * m + i] != expected;
        }
    }
    munmap(map, body + page);
    free(a);
    free(c);
    ASSERT_EQUAL(0, bad);
}
#endif

#endif
