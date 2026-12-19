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
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE
GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF
THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

**********************************************************************************/

/*
 * OMP_THREAD_LIMIT below the number of CPUs: an OpenMP team then has fewer
 * threads than omp_get_max_threads() reports, and the jobs of a threaded
 * level-3 driver that no thread picks up leave the others waiting forever.  The
 * case runs only when such a limit is in effect; `make run_test` and CTest run
 * this suite a second time with OMP_THREAD_LIMIT=2.
 */

#include "openblas_utest.h"
#include <cblas.h>
#ifdef USE_OPENMP
#include <omp.h>
#endif

#if defined(USE_OPENMP) && defined(BUILD_DOUBLE) && defined(_OPENMP) && (_OPENMP >= 200805)

#define TL_N 512

static void tl_dgemm(double *a, double *b, double *c)
{
  int i;
  for (i = 0; i < TL_N * TL_N; i++) { a[i] = 1.0; b[i] = 2.0; c[i] = -1.0; }
  cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, TL_N, TL_N, TL_N,
              1.0, a, TL_N, b, TL_N, 0.0, c, TL_N);
  for (i = 0; i < TL_N * TL_N; i++) ASSERT_DBL_NEAR_TOL(2.0 * TL_N, c[i], 0.0);
}

CTEST(omp_thread_limit, dgemm)
{
  int limit = omp_get_thread_limit();
  int procs = openblas_get_num_procs();
  int saved = omp_get_max_threads();
  double *a, *b, *c;

  if (limit >= procs || limit >= omp_get_max_threads()) {
    CTEST_LOG("skipped: OMP_THREAD_LIMIT (%d) is not below the thread count", limit);
    return;
  }
  if (omp_in_parallel()) {
    CTEST_LOG("skipped: called inside a parallel region");
    return;
  }

  a = (double *)malloc(sizeof(double) * TL_N * TL_N);
  b = (double *)malloc(sizeof(double) * TL_N * TL_N);
  c = (double *)malloc(sizeof(double) * TL_N * TL_N);
  ASSERT_TRUE(a != NULL && b != NULL && c != NULL);

  /* the default thread count, taken from omp_get_max_threads() */
  tl_dgemm(a, b, c);
  ASSERT_TRUE(openblas_get_num_threads() <= limit);

  /* an explicit request for more threads than the limit admits */
  openblas_set_num_threads(procs);
  tl_dgemm(a, b, c);
  ASSERT_TRUE(openblas_get_num_threads() <= limit);

  /* and an OpenMP thread count below that explicit one */
  omp_set_num_threads(1);
  tl_dgemm(a, b, c);
  omp_set_num_threads(saved);

  free(a); free(b); free(c);
}

#endif
