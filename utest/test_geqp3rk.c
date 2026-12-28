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

#include "openblas_utest.h"

/*
 * The C translations of CGEQP3RK and ZGEQP3RK used the largest column norm
 * before setting it, so the result depended on what was left on the stack.
 * Fill the stack below the caller with a known byte right before the call, so
 * that such a read sees 0 (matrix taken for zero) or NaN instead of a value
 * that may happen to work.
 */
static void fill_stack(int byte)
{
  volatile unsigned char buf[4096];
  size_t i;
  for (i = 0; i < sizeof(buf); i++) buf[i] = (unsigned char)byte;
}

/* called through a volatile pointer to keep it from being inlined */
static void (*volatile fill_stack_ptr)(int) = fill_stack;

static const int fill_bytes[2] = {0x00, 0xff};

#ifdef BUILD_COMPLEX
void BLASFUNC(cgeqp3rk)(blasint *, blasint *, blasint *, blasint *, float *, float *,
                        float *, blasint *, blasint *, float *, float *, blasint *,
                        float *, float *, blasint *, float *, blasint *, blasint *);

CTEST(geqp3rk, c_full_rank_diagonal)
{
  int t;
  for (t = 0; t < 2; t++) {
    blasint m = 2, n = 2, nrhs = 0, kmax = 2, lda = 2;
    blasint lwork = 64, query = -1, k = -1, info = -1;
    blasint jpiv[2], iwork[2];
    float a[8] = {3.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 2.0f, 0.0f};
    float abstol = -1.0f, reltol = -1.0f, maxnrm = -1.0f, relmaxnrm = -1.0f;
    float tau[4], work[128], rwork[4];

    /* the workspace query also gets lazy symbol binding out of the way,
       which would otherwise overwrite the filled stack */
    BLASFUNC(cgeqp3rk)(&m, &n, &nrhs, &kmax, &abstol, &reltol, a, &lda, &k, &maxnrm,
                       &relmaxnrm, jpiv, tau, work, &query, rwork, iwork, &info);
    ASSERT_EQUAL(0, info);

    fill_stack_ptr(fill_bytes[t]);
    BLASFUNC(cgeqp3rk)(&m, &n, &nrhs, &kmax, &abstol, &reltol, a, &lda, &k, &maxnrm,
                       &relmaxnrm, jpiv, tau, work, &lwork, rwork, iwork, &info);
    ASSERT_EQUAL(0, info);
    ASSERT_EQUAL(2, k);
    ASSERT_TRUE(maxnrm == 0.0f);
  }
}
#endif

#ifdef BUILD_COMPLEX16
void BLASFUNC(zgeqp3rk)(blasint *, blasint *, blasint *, blasint *, double *, double *,
                        double *, blasint *, blasint *, double *, double *, blasint *,
                        double *, double *, blasint *, double *, blasint *, blasint *);

CTEST(geqp3rk, z_full_rank_diagonal)
{
  int t;
  for (t = 0; t < 2; t++) {
    blasint m = 2, n = 2, nrhs = 0, kmax = 2, lda = 2;
    blasint lwork = 64, query = -1, k = -1, info = -1;
    blasint jpiv[2], iwork[2];
    double a[8] = {3.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0};
    double abstol = -1.0, reltol = -1.0, maxnrm = -1.0, relmaxnrm = -1.0;
    double tau[4], work[128], rwork[4];

    BLASFUNC(zgeqp3rk)(&m, &n, &nrhs, &kmax, &abstol, &reltol, a, &lda, &k, &maxnrm,
                       &relmaxnrm, jpiv, tau, work, &query, rwork, iwork, &info);
    ASSERT_EQUAL(0, info);

    fill_stack_ptr(fill_bytes[t]);
    BLASFUNC(zgeqp3rk)(&m, &n, &nrhs, &kmax, &abstol, &reltol, a, &lda, &k, &maxnrm,
                       &relmaxnrm, jpiv, tau, work, &lwork, rwork, iwork, &info);
    ASSERT_EQUAL(0, info);
    ASSERT_EQUAL(2, k);
    ASSERT_TRUE(maxnrm == 0.0);
  }
}
#endif
