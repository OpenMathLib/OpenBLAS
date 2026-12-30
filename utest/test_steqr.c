/***************************************************************************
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
*****************************************************************************/

#include <float.h>
#include "openblas_utest.h"

/*
 * Eigenvectors of tridiagonal matrices: small ones, and ones that are large
 * enough for LASRK to rotate many columns together and to use threads. The
 * absolute values on the diagonal rise or fall, for the QL and the QR
 * iteration, and one zero in E splits the matrix.
 */

#define TEST_STEQR(name, FLOAT, comp, EPS)                                                                            \
void BLASFUNC(name)(char *, blasint *, FLOAT *, FLOAT *, FLOAT *, blasint *, FLOAT *, blasint *);                     \
                                                                                                                      \
static double check_##name(blasint n, int rising) {                                                                   \
  blasint i, j, k, info = -1, ldz = n + 1;                                                                            \
  FLOAT *d = (FLOAT *)malloc(n * sizeof(FLOAT)), *e = (FLOAT *)malloc(n * sizeof(FLOAT));                             \
  FLOAT *d0 = (FLOAT *)malloc(n * sizeof(FLOAT)), *e0 = (FLOAT *)malloc(n * sizeof(FLOAT));                           \
  FLOAT *z = (FLOAT *)malloc(n * ldz * comp * sizeof(FLOAT)), *work = (FLOAT *)malloc(2 * n * sizeof(FLOAT));         \
  FLOAT *x, *y;                                                                                                       \
  double r, sum, worst = 0;                                                                                           \
                                                                                                                      \
  for (i = 0; i < n; i++) {                                                                                           \
    d[i] = d0[i] = (i % 3 - 1) * (FLOAT)(rising ? i + 1 : n - i) / n;                                                 \
    e[i] = e0[i] = (i == n / 3) ? 0 : (FLOAT)(i % 7 + 1) / 8;                                                         \
  }                                                                                                                   \
  BLASFUNC(name)("I", &n, d, e, z, &ldz, work, &info);                                                                \
  if (info != 0) worst = 1e30;                                                                                        \
                                                                                                                      \
  for (j = 0; j < n; j++) {                                                                                           \
    x = z + j * ldz * comp;                                                                                           \
    if (j > 0 && d[j] < d[j - 1]) worst = 1e30;                                                                       \
    /* T * z = d * z */                                                                                               \
    for (i = 0; i < n * comp; i++) {                                                                                  \
      k = i / comp;                                                                                                   \
      r = ((double)d0[k] - d[j]) * x[i];                                                                              \
      if (k > 0)     r += (double)e0[k - 1] * x[i - comp];                                                            \
      if (k < n - 1) r += (double)e0[k] * x[i + comp];                                                                \
      if (isnan(r)) worst = 1e30;                                                                                     \
      worst = MAX(worst, fabs(r));                                                                                    \
    }                                                                                                                 \
    /* orthonormal vectors */                                                                                         \
    for (k = 0; k <= j; k++) {                                                                                        \
      y = z + k * ldz * comp;                                                                                         \
      sum = (j == k) ? -1 : 0;                                                                                        \
      for (i = 0; i < n * comp; i++) sum += (double)x[i] * y[i];                                                      \
      worst = MAX(worst, fabs(sum));                                                                                  \
    }                                                                                                                 \
  }                                                                                                                   \
  free(d); free(e); free(d0); free(e0); free(z); free(work);                                                          \
  return worst / (n * EPS);                                                                                           \
}                                                                                                                     \
                                                                                                                      \
CTEST(steqr, name) {                                                                                                  \
  blasint n[] = {1, 2, 7, 30, 129, 300}, i;                                                                           \
  for (i = 0; i < 6; i++) {                                                                                           \
    ASSERT_DBL_NEAR_TOL(0.0, check_##name(n[i], 0), 10.0);                                                            \
    ASSERT_DBL_NEAR_TOL(0.0, check_##name(n[i], 1), 10.0);                                                            \
  }                                                                                                                   \
}

#ifdef BUILD_SINGLE
TEST_STEQR(ssteqr, float, 1, FLT_EPSILON)
#endif
#ifdef BUILD_DOUBLE
TEST_STEQR(dsteqr, double, 1, DBL_EPSILON)
#endif
#ifdef BUILD_COMPLEX
TEST_STEQR(csteqr, float, 2, FLT_EPSILON)
#endif
#ifdef BUILD_COMPLEX16
TEST_STEQR(zsteqr, double, 2, DBL_EPSILON)
#endif
