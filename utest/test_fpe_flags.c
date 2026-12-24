/*****************************************************************************
Copyright (c) 2026, The OpenBLAS Project
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

   1. Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.

   2. Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in
      the documentation and/or other materials provided with the
      distribution.
   3. Neither the name of the OpenBLAS project nor the names of
      its contributors may be used to endorse or promote products
      derived from this software without specific prior written
      permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE
USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

**********************************************************************************/

/* BLAS calls on harmless finite numbers must not leave floating-point exception flags of errors behind, and must keep
   the flags that were set before. The matrix units of arm64 cpus (SME) set all flags when streaming mode is entered or left;
   NumPy, for example, turns the flags into warnings. One thread, because the flags belong to the calling thread. */
#if defined(__aarch64__)

#include <fenv.h>
#include <stdlib.h>
#include "openblas_utest.h"
#include "cblas.h"
#ifdef USE_OPENMP
#include <omp.h>
#endif

#define ERROR_FLAGS (FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW)
#define MAX_N 200

/* Not openblas_set_num_threads() with OpenMP: OpenBLAS would ignore omp_set_num_threads() in the tests after this one. */
static int set_threads(int n)
{
#ifdef USE_OPENMP
    int before = omp_get_max_threads();
    omp_set_num_threads(n);
#else
    int before = openblas_get_num_threads();
    openblas_set_num_threads(n);
#endif
    return before;
}

/* Run a call twice: once with no flag set before, once with one that has to survive. */
#define CHECK_FLAGS(call)                                          \
    do {                                                           \
        feclearexcept(FE_ALL_EXCEPT);                              \
        call;                                                      \
        ASSERT_EQUAL(0, fetestexcept(ERROR_FLAGS));                \
        feraiseexcept(FE_DIVBYZERO);                               \
        call;                                                      \
        ASSERT_EQUAL(FE_DIVBYZERO, fetestexcept(ERROR_FLAGS));     \
        feclearexcept(FE_ALL_EXCEPT);                              \
    } while (0)

/* Sizes below and above the limits from which the SME kernels are used */
static blasint sizes[] = { 5, 24, 64, MAX_N };

#define FPE_FLAGS_TEST(NAME, FLOAT, GEMM, GEMV, SYMM, SYRK, SYR2K, TRMM, TRSM)                      \
CTEST(fpe_flags, NAME)                                                                              \
{                                                                                                   \
    FLOAT *a = malloc(MAX_N * MAX_N * sizeof(FLOAT)), *b = malloc(MAX_N * MAX_N * sizeof(FLOAT));    \
    FLOAT *c = calloc(MAX_N * MAX_N, sizeof(FLOAT)), one = 1, zero = 0;                             \
    blasint inc = 1, n;                                                                             \
    size_t s;                                                                                       \
    int i, threads = set_threads(1);                                                                \
                                                                                                    \
    ASSERT_NOT_NULL(a); ASSERT_NOT_NULL(b); ASSERT_NOT_NULL(c);                                     \
    for (s = 0; s < sizeof(sizes) / sizeof(sizes[0]); s++) {                                        \
        n = sizes[s];                                                                               \
        for (i = 0; i < n * n; i++) {                                                               \
            a[i] = (FLOAT)(i % 7 + 1) / 8;                                                          \
            b[i] = (FLOAT)(i % 11 + 1) / 16;                                                        \
        }                                                                                           \
        for (i = 0; i < n; i++) a[i * n + i] = (FLOAT)(2 * n); /* well conditioned for TRSM */       \
        CHECK_FLAGS(BLASFUNC(GEMM)("N", "T", &n, &n, &n, &one, a, &n, b, &n, &zero, c, &n));         \
        CHECK_FLAGS(BLASFUNC(GEMV)("N", &n, &n, &one, a, &n, b, &inc, &zero, c, &inc));             \
        CHECK_FLAGS(BLASFUNC(GEMV)("T", &n, &n, &one, a, &n, b, &inc, &zero, c, &inc));             \
        CHECK_FLAGS(BLASFUNC(SYMM)("L", "U", &n, &n, &one, a, &n, b, &n, &zero, c, &n));             \
        CHECK_FLAGS(BLASFUNC(SYRK)("L", "N", &n, &n, &one, a, &n, &zero, c, &n));                   \
        CHECK_FLAGS(BLASFUNC(SYR2K)("U", "T", &n, &n, &one, a, &n, b, &n, &zero, c, &n));            \
        CHECK_FLAGS(BLASFUNC(TRSM)("L", "L", "N", "N", &n, &n, &one, a, &n, b, &n));                 \
        CHECK_FLAGS(BLASFUNC(TRMM)("R", "U", "T", "N", &n, &n, &one, b, &n, c, &n));                 \
    }                                                                                               \
    set_threads(threads);                                                                           \
    free(a); free(b); free(c);                                                                      \
}

#ifdef BUILD_SINGLE
FPE_FLAGS_TEST(single, float, sgemm, sgemv, ssymm, ssyrk, ssyr2k, strmm, strsm)
#endif
#ifdef BUILD_DOUBLE
FPE_FLAGS_TEST(double_, double, dgemm, dgemv, dsymm, dsyrk, dsyr2k, dtrmm, dtrsm)
#endif

#if defined(BUILD_SINGLE) && !defined(NO_CBLAS)
/* The row-major calls with tightly packed matrices have SME kernels of their own. */
CTEST(fpe_flags, single_row_major)
{
    float *a = malloc(MAX_N * MAX_N * sizeof(float)), *b = malloc(MAX_N * MAX_N * sizeof(float));
    float *c = calloc(MAX_N * MAX_N, sizeof(float));
    blasint n;
    size_t s;
    int i, threads = set_threads(1);

    ASSERT_NOT_NULL(a); ASSERT_NOT_NULL(b); ASSERT_NOT_NULL(c);
    for (i = 0; i < MAX_N * MAX_N; i++) {
        a[i] = (float)(i % 7 + 1) / 8;
        b[i] = (float)(i % 11 + 1) / 16;
    }
    for (s = 0; s < sizeof(sizes) / sizeof(sizes[0]); s++) {
        n = sizes[s];
        CHECK_FLAGS(cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0f, a, n, b, n, 0.0f, c, n));
        CHECK_FLAGS(cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 0.5f, a, n, b, n, 0.5f, c, n));
        CHECK_FLAGS(cblas_ssymm(CblasRowMajor, CblasLeft, CblasUpper, n, n, 0.5f, a, n, b, n, 0.5f, c, n));
        CHECK_FLAGS(cblas_ssyrk(CblasRowMajor, CblasLower, CblasNoTrans, n, n, 0.5f, a, n, 0.5f, c, n));
        CHECK_FLAGS(cblas_ssyr2k(CblasRowMajor, CblasUpper, CblasTrans, n, n, 0.5f, a, n, b, n, 0.5f, c, n));
        CHECK_FLAGS(cblas_strmm(CblasRowMajor, CblasLeft, CblasUpper, CblasNoTrans, CblasNonUnit, n, n, 0.01f, a, n, c, n));
    }
    set_threads(threads);
    free(a); free(b); free(c);
}
#endif
#endif
