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

/* xORGQR and xUNGQR: the first n columns of Q = H(1) * ... * H(k), from the reflectors that xGEQRF returns.
 *
 * As in the reference implementation, blocks of NB reflectors I - V * T * V**H are applied one after
 * the other, the last one first.  Everything else is matrix products here:
 *
 * - The products V**H * V of the whole block give T.  xGEMV is faster than xSYRK if the block fits into
 *   the cache.
 * - The columns behind the block are still zero in its rows, which saves one triangular product.
 * - The columns of the block itself are those of I - V * W with W = T * V1**H, where V1 is the unit
 *   lower triangle of V.  W is upper triangular, so they are calculated in place.
 *
 * The upper triangle of a block is not needed any more when its turn comes.  It gets the zeros and ones
 * of V, so that V is an ordinary matrix in the products. */

#include <float.h>
#include <string.h>
#include "common.h"

#if defined(COMPLEX) && defined(DOUBLE)
#define ERROR_NAME "ZUNGQR"
#define GEMM	BLASFUNC(zgemm)
#define TRMM	BLASFUNC(ztrmm)
#define RANK_K	BLASFUNC(zherk)
#define GEMV	BLASFUNC(zgemv)
#define SCAL	BLASFUNC(zscal)
#define GER	BLASFUNC(zgerc)
#elif defined(COMPLEX)
#define ERROR_NAME "CUNGQR"
#define GEMM	BLASFUNC(cgemm)
#define TRMM	BLASFUNC(ctrmm)
#define RANK_K	BLASFUNC(cherk)
#define GEMV	BLASFUNC(cgemv)
#define SCAL	BLASFUNC(cscal)
#define GER	BLASFUNC(cgerc)
#elif defined(DOUBLE)
#define ERROR_NAME "DORGQR"
#define GEMM	BLASFUNC(dgemm)
#define TRMM	BLASFUNC(dtrmm)
#define RANK_K	BLASFUNC(dsyrk)
#define GEMV	BLASFUNC(dgemv)
#define SCAL	BLASFUNC(dscal)
#define GER	BLASFUNC(dger)
#else
#define ERROR_NAME "SORGQR"
#define GEMM	BLASFUNC(sgemm)
#define TRMM	BLASFUNC(strmm)
#define RANK_K	BLASFUNC(ssyrk)
#define GEMV	BLASFUNC(sgemv)
#define SCAL	BLASFUNC(sscal)
#define GER	BLASFUNC(sger)
#endif

#ifdef COMPLEX
#define CTRANS "C"
#define FEW_COLUMNS 12
#else
#define CTRANS "T"
#define FEW_COLUMNS 7
#endif

#ifdef DOUBLE
#define REAL_EPSILON	DBL_EPSILON
#else
#define REAL_EPSILON	FLT_EPSILON
#endif

#define NB_MAX 64

/* Triangular products use several threads only if each of them gets this much work */
#ifdef COMPLEX
#define WORK_PER_THREAD 16384.
#else
#define WORK_PER_THREAD 131072.
#endif

/* Small blocks are faster for small matrices, unless there are many more rows than columns. */
static BLASLONG get_nb(BLASLONG m, BLASLONG k) {
  if (k <= 128 && m <= 8 * k) return 8;
  return k < 700 ? 32 : NB_MAX;
}

/* Applies one reflector after the other, as xORG2R does, which is faster for one of them or few columns */
static void few_reflectors(BLASLONG m, BLASLONG n, BLASLONG k, FLOAT *a, blasint *ldA, const FLOAT *tau, FLOAT *work) {
  const BLASLONG lda = *ldA;
  FLOAT one[2] = { ONE, ZERO }, zero[2] = { ZERO, ZERO }, minus_tau[2] = { ZERO, ZERO };
  BLASLONG i;
  blasint rows, columns, inc = 1;

  for (i = k - 1; i >= 0; i--) {
    FLOAT *v = a + (i + i * lda) * COMPSIZE;

    rows = m - i;
    columns = n - i - 1;
    minus_tau[0] = -tau[i * COMPSIZE];
#ifdef COMPLEX
    minus_tau[1] = -tau[i * COMPSIZE + 1];
#endif
    if (columns > 0) {
      v[0] = ONE;
#ifdef COMPLEX
      v[1] = ZERO;
#endif
      GEMV(CTRANS, &rows, &columns, one, v + lda * COMPSIZE, ldA, v, &inc, zero, work, &inc);
      GER(&rows, &columns, minus_tau, v, &inc, work, &inc, v + lda * COMPSIZE, ldA);
    }
    rows--;
    SCAL(&rows, minus_tau, v + COMPSIZE, &inc);
    v[0] = ONE + minus_tau[0];
#ifdef COMPLEX
    v[1] = minus_tau[1];
#endif
    memset(v - i * COMPSIZE, 0, i * COMPSIZE * sizeof(FLOAT));
  }
}

/* Returns the optimal LWORK in WORK(1).  A number that is not exact in FLOAT must not get smaller. */
static void set_size(FLOAT *work, blasint size) {
  work[0] = size;
  if ((blasint)work[0] < size) work[0] *= 1 + REAL_EPSILON;
#ifdef COMPLEX
  work[1] = ZERO;
#endif
}

/* B := alpha * T * B or, with right != 0, B := alpha * B * T, for an upper triangle T with leading dimension NB_MAX.
 * xTRMM wakes all threads even for small products, where that costs more time than it saves. */
static void upper_trmm(int right, blasint m, blasint n, FLOAT *alpha, FLOAT *t, FLOAT *b, blasint ldb, FLOAT *buffer) {
  FLOAT *sa = (FLOAT *)((BLASLONG)buffer + GEMM_OFFSET_A);
  FLOAT *sb = (FLOAT *)(((BLASLONG)sa + ((GEMM_P * GEMM_Q * COMPSIZE * SIZE + GEMM_ALIGN) & ~GEMM_ALIGN)) + GEMM_OFFSET_B);
  blas_arg_t args;

#ifdef SMP
  if ((double)m * n * ((right ? n : m) + 64) >= num_cpu_avail(3) * WORK_PER_THREAD) {
    blasint ld = NB_MAX;
    TRMM(right ? "R" : "L", "U", "N", "N", &m, &n, alpha, t, &ld, b, &ldb);
    return;
  }
#endif
  memset(&args, 0, sizeof(args));
  args.m = m;
  args.n = n;
  args.a = t;
  args.lda = NB_MAX;
  args.b = b;
  args.ldb = ldb;
  args.beta = alpha;
  (right ? TRMM_RNUN : TRMM_LNUN)(&args, NULL, NULL, sa, sb, 0);
}

/* Column i of T is -tau(i) * T * (V**H * v(i)).  On entry, t has the products V**H * V above its diagonal. */
static void products_to_t(BLASLONG n, const FLOAT *tau, FLOAT *t) {
  BLASLONG i, j, l;

  for (i = 0; i < n; i++) {
    FLOAT *t_i = t + i * NB_MAX * COMPSIZE;
#ifndef COMPLEX
    for (j = 0; j < i; j++) t_i[j] *= -tau[i];
    for (l = 0; l < i; l++) {	/* t_i := T * t_i, column by column */
      const FLOAT *t_l = t + l * NB_MAX, x = t_i[l];
      for (j = 0; j < l; j++) t_i[j] += x * t_l[j];
      t_i[l] = x * t_l[l];
    }
    t_i[i] = tau[i];
#else
    const FLOAT tau_re = tau[2 * i], tau_im = tau[2 * i + 1];
    for (j = 0; j < i; j++) {
      const FLOAT re = t_i[2 * j], im = t_i[2 * j + 1];
      t_i[2 * j]     = tau_im * im - tau_re * re;
      t_i[2 * j + 1] = -tau_re * im - tau_im * re;
    }
    for (l = 0; l < i; l++) {
      const FLOAT *t_l = t + l * NB_MAX * COMPSIZE, re = t_i[2 * l], im = t_i[2 * l + 1];
      for (j = 0; j < l; j++) {
	t_i[2 * j]     += re * t_l[2 * j] - im * t_l[2 * j + 1];
	t_i[2 * j + 1] += re * t_l[2 * j + 1] + im * t_l[2 * j];
      }
      t_i[2 * l]     = re * t_l[2 * l] - im * t_l[2 * l + 1];
      t_i[2 * l + 1] = re * t_l[2 * l + 1] + im * t_l[2 * l];
    }
    t_i[2 * i] = tau_re;
    t_i[2 * i + 1] = tau_im;
#endif
  }
}

OPENBLAS_EXPORT
void NAME(blasint *M, blasint *N, blasint *K, FLOAT *a, blasint *ldA, FLOAT *tau, FLOAT *work, blasint *lWork,
	  blasint *Info) {
  const BLASLONG m = *M, n = *N, k = *K, lda = *ldA;
  const BLASLONG nb = get_nb(m, k);
  const int query = *lWork == -1;
  FLOAT one[2] = { ONE, ZERO }, minus_one[2] = { -ONE, ZERO }, zero[2] = { ZERO, ZERO };
  FLOAT *t, *w, *buffer;
  BLASLONG start, i, j;
  blasint info = 0, rows, columns, below, count, ld = NB_MAX, inc = 1;

  PRINT_DEBUG_NAME;

  if (*lWork < MAX(1, n) && !query) info = 8;
  if (lda < MAX(1, m)) info = 5;
  if (k < 0 || k > n) info = 3;
  if (n < 0 || n > m) info = 2;
  if (m < 0) info = 1;
  if (info) {
    BLASFUNC(xerbla)(ERROR_NAME, &info, sizeof(ERROR_NAME) - 1);
    *Info = -info;
    return;
  }

  *Info = 0;
  set_size(work, n > 0 ? n * nb : 1);
  if (query || n == 0) return;

  /* The columns without a reflector are those of the unit matrix */
  for (j = k; j < n; j++) {
    memset(a + j * lda * COMPSIZE, 0, m * COMPSIZE * sizeof(FLOAT));
    a[(j + j * lda) * COMPSIZE] = ONE;
  }

  if (k <= 1 || n <= FEW_COLUMNS || (n <= 16 && 3 * n <= m)) {
    few_reflectors(m, n, k, a, ldA, tau, work);
  } else {
    t = (FLOAT *)blas_memory_alloc(1);
    buffer = (FLOAT *)blas_memory_alloc(1);
    w = t + NB_MAX * NB_MAX * COMPSIZE;

    for (start = (k - 1) / nb * nb; start >= 0; start -= nb) {
      FLOAT *v = a + (start + start * lda) * COMPSIZE;

      rows = m - start;
      columns = MIN(nb, k - start);
      below = rows - columns;
      for (j = 0; j < columns; j++) {
	memset(v + j * lda * COMPSIZE, 0, j * COMPSIZE * sizeof(FLOAT));
	v[(j + j * lda) * COMPSIZE] = ONE;
#ifdef COMPLEX
	v[(j + j * lda) * COMPSIZE + 1] = ZERO;
#endif
      }

      if (columns <= 32 && rows <= 4000) {
	for (j = 1; j < columns; j++) {
	  blasint above = j, length = rows - j;
	  GEMV(CTRANS, &length, &above, one, v + j * COMPSIZE, ldA, v + (j + j * lda) * COMPSIZE, &inc, zero,
	       t + j * NB_MAX * COMPSIZE, &inc);
	}
      } else {
	RANK_K("U", CTRANS, &columns, &rows, one, v, ldA, zero, t, &ld);
      }
      products_to_t(columns, tau + start * COMPSIZE, t);

      /* C := C - V * T * V**H * C for the columns behind the block, as many at once as work has space for */
      for (j = start + columns; j < n; j += count) {
	FLOAT *c_j = a + (start + j * lda) * COMPSIZE;
	count = MIN(n - j, *lWork / columns);
	GEMM(CTRANS, "N", &columns, &count, &below, one, v + columns * COMPSIZE, ldA, c_j + columns * COMPSIZE, ldA,
	     zero, work, &columns);
	upper_trmm(0, columns, count, minus_one, t, work, columns, buffer);
	GEMM("N", "N", &rows, &count, &columns, one, v, ldA, work, &columns, one, c_j, ldA);
      }

      /* W := -T * V1**H, and the block itself is V * W plus the unit matrix */
      for (j = 0; j < columns; j++) {
	for (i = 0; i <= j; i++) {
	  w[(i + j * NB_MAX) * COMPSIZE] = v[(j + i * lda) * COMPSIZE];
#ifdef COMPLEX
	  w[(i + j * NB_MAX) * COMPSIZE + 1] = -v[(j + i * lda) * COMPSIZE + 1];
#endif
	}
	memset(w + (j + 1 + j * NB_MAX) * COMPSIZE, 0, (columns - j - 1) * COMPSIZE * sizeof(FLOAT));
      }
      upper_trmm(0, columns, columns, minus_one, t, w, NB_MAX, buffer);
      upper_trmm(1, rows, columns, one, w, v, lda, buffer);
      for (j = 0; j < columns; j++) {
	v[(j + j * lda) * COMPSIZE] += ONE;
	memset(v + (j * lda - start) * COMPSIZE, 0, start * COMPSIZE * sizeof(FLOAT));
      }
    }
    blas_memory_free(buffer);
    blas_memory_free(t);
  }

  set_size(work, n * nb);
}
