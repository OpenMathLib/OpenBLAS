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

/*
 * Regression tests for the threaded GEMM3M driver (driver/level3/level3_gemm3m_thread.c).
 *
 * Previously, when GEMM3M_P * nthreads > m * switch_ratio, the driver split N with
 * gemm_thread_n(..., gemm_driver, ...), nesting exec_blas() inside exec_blas() and
 * deadlocking under OpenMP (#6302).  These cases exercise 2D (nthreads_m x nthreads_n)
 * partitioning, pure-N and pure-M splits (including empty N slices), multi-M-tile and
 * multi-K-block paths, and alpha == (0, 0) threaded beta scaling for both zgemm3m and
 * cgemm3m.
 *
 * Small integer inputs keep every product and sum exact in float and double, so the
 * 3M result must equal GEMM bit-for-bit and padding rows (ldc > m) must stay unchanged.
 */

#include "openblas_utest.h"
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <cblas.h>
#ifdef USE_OPENMP
#include <omp.h>
#endif

#if defined(SMP) && !defined(USE_SIMPLE_THREADED_LEVEL3) && !defined(NO_CBLAS) && \
    (defined(BUILD_COMPLEX) || defined(BUILD_COMPLEX16))

static int gm3_saved, gm3_tmax;

static void gm3_begin(void)
{
  int procs = openblas_get_num_procs();
#ifdef USE_OPENMP
  gm3_saved = omp_get_max_threads();
  gm3_tmax = gm3_saved;
#if defined(_OPENMP) && (_OPENMP >= 200805)
  {
    int limit = omp_get_thread_limit();
    if (limit > 0 && gm3_tmax > limit) gm3_tmax = limit;
  }
#endif
  if (omp_get_dynamic() || omp_in_parallel()) gm3_tmax = 1;
#else
  gm3_saved = openblas_get_num_threads();
  gm3_tmax = MAX_CPU_NUMBER;
#endif
  if (gm3_tmax > MAX_CPU_NUMBER) gm3_tmax = MAX_CPU_NUMBER;
  if (gm3_tmax > procs) gm3_tmax = procs;
  if (gm3_tmax > 8) gm3_tmax = 8;
  if (gm3_tmax < 2) CTEST_LOG("fewer than two threads available: no threaded case runs");
}

static int gm3_set(int T)
{
  if (T > gm3_tmax) return 0;
#ifdef USE_OPENMP
  omp_set_num_threads(T);
  return T;
#else
  openblas_set_num_threads(T);
  return openblas_get_num_threads() == T ? T : 0;
#endif
}

static void gm3_end(void)
{
#ifdef USE_OPENMP
  omp_set_num_threads(gm3_saved);
#else
  openblas_set_num_threads(gm3_saved);
#endif
}

static unsigned int gm3_seed;

static int gm3_rand(void) /* integers in [-2, 2] */
{
  gm3_seed = gm3_seed * 1103515245u + 12345u;
  return (int)((gm3_seed >> 16) % 5u) - 2;
}

typedef struct {
  CBLAS_TRANSPOSE ta, tb;
  blasint m, n, k, pad_c;
  int ar, ai, br, bi;
} gm3_case;

static const gm3_case gm3_cases[] = {
  /* m << n: triggers N partitioning even at 2 threads (deadlocked under OpenMP in #6302) */
  { CblasNoTrans,   CblasConjTrans,  64, 512,  64, 13,  1, -2, -1,  1 },
  /* 2D grid shape from #6302 */
  { CblasNoTrans,   CblasConjTrans, 240, 240,  60, 17,  2, -1,  1,  2 },
  /* m < 2 * switch_ratio: pure N-split (nthreads_m == 1) */
  { CblasConjTrans, CblasNoTrans,     7, 512,  64,  5, -1,  2,  0,  0 },
  /* n < switch_ratio * nthreads_m: pure M-split with empty per-thread N slices */
  { CblasTrans,     CblasTrans,     512,   5,  64,  7,  1,  1,  1,  0 },
  /* multiple M tiles (> CGEMM3M_P and > ZGEMM3M_P) on a 2D grid across all three 3M passes */
  { CblasNoTrans,   CblasNoTrans,   960, 256,  16, 11, -2,  1,  1, -1 },
  /* multiple K blocks (> CGEMM3M_Q and > ZGEMM3M_Q) */
  { CblasConjTrans, CblasConjTrans, 128, 128, 340,  9,  1,  2, -1,  1 },
  /* alpha == (0, 0) with m*n*k above SMP threshold: exercises threaded 2D beta scaling */
  { CblasNoTrans,   CblasConjTrans, 128, 128,  64,  5,  0,  0,  2, -1 },
};

static const int gm3_threads[] = { 2, 3, 4, 8 };

#ifdef BUILD_COMPLEX16
static void check_zgemm3m_case(const gm3_case *tc)
{
  blasint a_rows = (tc->ta == CblasNoTrans) ? tc->m : tc->k;
  blasint a_cols = (tc->ta == CblasNoTrans) ? tc->k : tc->m;
  blasint b_rows = (tc->tb == CblasNoTrans) ? tc->k : tc->n;
  blasint b_cols = (tc->tb == CblasNoTrans) ? tc->n : tc->k;
  blasint lda = (a_rows > 0 ? a_rows : 1) + 3;
  blasint ldb = (b_rows > 0 ? b_rows : 1) + 5;
  blasint ldc = tc->m + tc->pad_c;
  size_t sz_a = (size_t)lda * (size_t)(a_cols > 0 ? a_cols : 1) * 2;
  size_t sz_b = (size_t)ldb * (size_t)(b_cols > 0 ? b_cols : 1) * 2;
  size_t sz_c = (size_t)ldc * (size_t)tc->n * 2;
  double alpha[2] = { (double)tc->ar, (double)tc->ai };
  double beta[2]  = { (double)tc->br, (double)tc->bi };
  double *a, *b, *c1, *c2;
  size_t i;

  a  = (double *)malloc(sz_a * sizeof(double));
  b  = (double *)malloc(sz_b * sizeof(double));
  c1 = (double *)malloc(sz_c * sizeof(double));
  c2 = (double *)malloc(sz_c * sizeof(double));
  ASSERT_TRUE(a != NULL && b != NULL && c1 != NULL && c2 != NULL);

  for (i = 0; i < sz_a; i++) a[i] = (double)gm3_rand();
  for (i = 0; i < sz_b; i++) b[i] = (double)gm3_rand();
  for (i = 0; i < sz_c; i++) c1[i] = (double)gm3_rand();
  memcpy(c2, c1, sz_c * sizeof(double));

  cblas_zgemm(CblasColMajor, tc->ta, tc->tb, tc->m, tc->n, tc->k,
              alpha, a, lda, b, ldb, beta, c2, ldc);
  cblas_zgemm3m(CblasColMajor, tc->ta, tc->tb, tc->m, tc->n, tc->k,
                alpha, a, lda, b, ldb, beta, c1, ldc);

  for (i = 0; i < sz_c; i++) {
    ASSERT_DBL_NEAR_TOL(c2[i], c1[i], 0.0);
  }

  free(a); free(b); free(c1); free(c2);
}

CTEST(gemm3m_thread, zgemm3m)
{
  size_t ti, ci;
  gm3_seed = 0x6302u;
  gm3_begin();
  for (ti = 0; ti < sizeof(gm3_threads) / sizeof(gm3_threads[0]); ti++) {
    if (!gm3_set(gm3_threads[ti])) continue;
    for (ci = 0; ci < sizeof(gm3_cases) / sizeof(gm3_cases[0]); ci++) {
      check_zgemm3m_case(&gm3_cases[ci]);
    }
  }
  gm3_end();
}
#endif

#ifdef BUILD_COMPLEX
static void check_cgemm3m_case(const gm3_case *tc)
{
  blasint a_rows = (tc->ta == CblasNoTrans) ? tc->m : tc->k;
  blasint a_cols = (tc->ta == CblasNoTrans) ? tc->k : tc->m;
  blasint b_rows = (tc->tb == CblasNoTrans) ? tc->k : tc->n;
  blasint b_cols = (tc->tb == CblasNoTrans) ? tc->n : tc->k;
  blasint lda = (a_rows > 0 ? a_rows : 1) + 3;
  blasint ldb = (b_rows > 0 ? b_rows : 1) + 5;
  blasint ldc = tc->m + tc->pad_c;
  size_t sz_a = (size_t)lda * (size_t)(a_cols > 0 ? a_cols : 1) * 2;
  size_t sz_b = (size_t)ldb * (size_t)(b_cols > 0 ? b_cols : 1) * 2;
  size_t sz_c = (size_t)ldc * (size_t)tc->n * 2;
  float alpha[2] = { (float)tc->ar, (float)tc->ai };
  float beta[2]  = { (float)tc->br, (float)tc->bi };
  float *a, *b, *c1, *c2;
  size_t i;

  a  = (float *)malloc(sz_a * sizeof(float));
  b  = (float *)malloc(sz_b * sizeof(float));
  c1 = (float *)malloc(sz_c * sizeof(float));
  c2 = (float *)malloc(sz_c * sizeof(float));
  ASSERT_TRUE(a != NULL && b != NULL && c1 != NULL && c2 != NULL);

  for (i = 0; i < sz_a; i++) a[i] = (float)gm3_rand();
  for (i = 0; i < sz_b; i++) b[i] = (float)gm3_rand();
  for (i = 0; i < sz_c; i++) c1[i] = (float)gm3_rand();
  memcpy(c2, c1, sz_c * sizeof(float));

  cblas_cgemm(CblasColMajor, tc->ta, tc->tb, tc->m, tc->n, tc->k,
              alpha, a, lda, b, ldb, beta, c2, ldc);
  cblas_cgemm3m(CblasColMajor, tc->ta, tc->tb, tc->m, tc->n, tc->k,
                alpha, a, lda, b, ldb, beta, c1, ldc);

  for (i = 0; i < sz_c; i++) {
    ASSERT_DBL_NEAR_TOL((double)c2[i], (double)c1[i], 0.0);
  }

  free(a); free(b); free(c1); free(c2);
}

CTEST(gemm3m_thread, cgemm3m)
{
  size_t ti, ci;
  gm3_seed = 0x6303u;
  gm3_begin();
  for (ti = 0; ti < sizeof(gm3_threads) / sizeof(gm3_threads[0]); ti++) {
    if (!gm3_set(gm3_threads[ti])) continue;
    for (ci = 0; ci < sizeof(gm3_cases) / sizeof(gm3_cases[0]); ci++) {
      check_cgemm3m_case(&gm3_cases[ci]);
    }
  }
  gm3_end();
}
#endif

#endif
