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
 * Dynamic adjustment of the number of threads (OMP_DYNAMIC=true, omp_set_dynamic(1)): the
 * OpenMP runtime may give a team fewer threads than requested, e.g. libgomp subtracts the
 * load average.  The jobs of a threaded level-3 driver wait for each other, so a job that no
 * thread picks up leaves the others waiting forever.  Whether the runtime shrinks the team
 * depends on the load of the machine, so without the fix this case hangs only on a busy one.
 */

#include "openblas_utest.h"
#include <cblas.h>
#ifdef USE_OPENMP
#include <omp.h>
#endif

#if defined(USE_OPENMP) && defined(BUILD_DOUBLE)

#define DY_N 512

CTEST(omp_dynamic, dgemm)
{
  double *a, *b, *c;
  int i, saved;

  if (omp_in_parallel()) {
    CTEST_LOG("skipped: called inside a parallel region");
    return;
  }

  a = (double *)malloc(sizeof(double) * DY_N * DY_N);
  b = (double *)malloc(sizeof(double) * DY_N * DY_N);
  c = (double *)malloc(sizeof(double) * DY_N * DY_N);
  ASSERT_TRUE(a != NULL && b != NULL && c != NULL);
  for (i = 0; i < DY_N * DY_N; i++) { a[i] = 1.0; b[i] = 2.0; c[i] = -1.0; }

  saved = omp_get_dynamic();
  omp_set_dynamic(1);
  cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, DY_N, DY_N, DY_N,
              1.0, a, DY_N, b, DY_N, 0.0, c, DY_N);
  /* the caller's setting is left as it was */
  ASSERT_TRUE(omp_get_dynamic() != 0);
  omp_set_dynamic(saved);

  for (i = 0; i < DY_N * DY_N; i++) ASSERT_DBL_NEAR_TOL(2.0 * DY_N, c[i], 0.0);
  free(a); free(b); free(c);
}

#endif
