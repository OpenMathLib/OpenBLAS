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

/* xGEQRF: QR factorization of an m by n matrix.
 *
 * As in the reference implementation, panels of NB columns are factorized one after the other,
 * and each block reflector I - V * T * V**H is applied to the columns behind its panel by xLARFB.
 *
 * A panel is factorized recursively (Elmroth and Gustavson, IBM J. Res. Dev. 44(4), 2000,
 * 605-624): its left half, the update of its right half, its right half, and then the triangular
 * factor T of the panel from the factors of the halves.  So most of the work is matrix products,
 * and T needs no calculation of its own.
 *
 * Several threads divide the rows of a long panel.  All of them take the same steps, each with
 * its own rows, and add up their shares of the products V**H * A.  The first thread has the rows
 * of the triangle.  T and the other small matrices are calculated by each thread for itself. */

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "common.h"

#if defined(COMPLEX) && defined(DOUBLE)
#define ERROR_NAME "ZGEQRF"
#define GEMM	BLASFUNC(zgemm)
#define LARFB	BLASFUNC(zlarfb)
#define LARFG	BLASFUNC(zlarfg)
#elif defined(COMPLEX)
#define ERROR_NAME "CGEQRF"
#define GEMM	BLASFUNC(cgemm)
#define LARFB	BLASFUNC(clarfb)
#define LARFG	BLASFUNC(clarfg)
#elif defined(DOUBLE)
#define ERROR_NAME "DGEQRF"
#define GEMM	BLASFUNC(dgemm)
#define LARFB	BLASFUNC(dlarfb)
#define LARFG	BLASFUNC(dlarfg)
#else
#define ERROR_NAME "SGEQRF"
#define GEMM	BLASFUNC(sgemm)
#define LARFB	BLASFUNC(slarfb)
#define LARFG	BLASFUNC(slarfg)
#endif

/* y := y + A**H * x,  x := factor * x  and  A := A - conj(tau) * x * y**H */
#ifdef COMPLEX
#define CTRANS	"C"
#define PRODUCTS(M, N, A, LDA, X, Y, BUFFER)	GEMV_C(M, N, 0, ONE, ZERO, A, LDA, X, 1, Y, 1, BUFFER)
#define SCALE(N, FACTOR, X)			SCAL_K(N, 0, 0, (FACTOR)[0], (FACTOR)[1], X, 1, NULL, 0, NULL, 0)
#define SUBTRACT(M, N, TAU, X, Y, A, LDA, BUFFER) \
  GERC_K(M, N, 0, -(TAU)[0], (TAU)[1], X, 1, Y, 1, A, LDA, BUFFER)
#else
#define CTRANS	"T"
#define PRODUCTS(M, N, A, LDA, X, Y, BUFFER)	GEMV_T(M, N, 0, ONE, A, LDA, X, 1, Y, 1, BUFFER)
#define SCALE(N, FACTOR, X)			SCAL_K(N, 0, 0, (FACTOR)[0], X, 1, NULL, 0, NULL, 0)
#define SUBTRACT(M, N, TAU, X, Y, A, LDA, BUFFER) \
  GERU_K(M, N, 0, -(TAU)[0], X, 1, Y, 1, A, LDA, BUFFER)
#endif

#ifdef DOUBLE
#define REAL_MIN	DBL_MIN
#define ROOT	sqrt
#define ABS	fabs
#define REAL_MAX	DBL_MAX
#define REAL_EPSILON	DBL_EPSILON
#else
#define REAL_MIN	FLT_MIN
#define ROOT	sqrtf
#define ABS	fabsf
#define REAL_MAX	FLT_MAX
#define REAL_EPSILON	FLT_EPSILON
#endif

void LARFB(char *, char *, char *, char *, blasint *, blasint *, blasint *, FLOAT *, blasint *,
	   FLOAT *, blasint *, FLOAT *, blasint *, FLOAT *, blasint *);
void LARFG(blasint *, FLOAT *, FLOAT *, blasint *, FLOAT *);

/* The last panel has up to NB_MAX columns, the others have get_nb(rest) if rest columns are left. */
#define NB_MAX 96
/* The recursion ends with less than 2 * leaf columns.  leaf is 8 if so many columns fit into an
 * L1 cache of this size in bytes, and 4 otherwise. */
#define L1_SIZE 32768
#define MAX_COLUMNS 16
/* The least size of the part of a column that a thread gets, in bytes */
#define MIN_SHARE 8192

#ifndef CACHE_LINE_SIZE
#define CACHE_LINE_SIZE 8
#endif
/* The number of elements of the largest matrix that the threads add up */
#define SUM_SIZE (NB_MAX / 2 * NB_MAX / 2 * COMPSIZE)

#if defined(SMP) && !defined(USE_SIMPLE_THREADED_LEVEL3)
#define PARALLEL
/* A thread that has waited for so many turns gives its CPU away.  If other programs use CPUs too, the
 * thread that it waits for may need it.  Without them the waits are shorter. */
#define SPINS 10000
#ifdef OS_WINDOWS
#define YIELD_CPU SwitchToThread()
#else
#include <sched.h>
#define YIELD_CPU sched_yield()
#endif
#endif

typedef struct {
  FLOAT *a, *tau;
  BLASLONG m, n, lda, leaf;
  int need_t;
#ifdef PARALLEL
  int nthreads;
  FLOAT *sums;			/* two places of SUM_SIZE numbers for each thread */
  _Atomic BLASLONG *round;	/* the last sum that each thread has given its share to */
#endif
} panel_t;

typedef struct {
  panel_t *panel;
  int top;		/* this thread has the rows of the triangle */
  BLASLONG others;	/* the number of rows below the ones of this thread */
  FLOAT *t, *w;		/* the factor T, with leading dimension NB_MAX, and workspace */
  FLOAT *sa, *sb;
#ifdef PARALLEL
  BLASLONG mypos, round;
#endif
} worker_t;

/* Adds up the n numbers x of all threads */
static void add_up(worker_t *p, FLOAT *x, BLASLONG n) {
#ifdef PARALLEL
  const int nthreads = p -> panel -> nthreads;
  _Atomic BLASLONG *round = p -> panel -> round;
  FLOAT *place;
  BLASLONG i, j, spins;

  if (nthreads == 1) return;

  /* A thread that writes its share of a sum has seen that all others gave theirs to the last sum,
   * so nobody reads the sum before that any more: two places are enough. */
  p -> round++;
  place = p -> panel -> sums + (p -> round & 1) * nthreads * SUM_SIZE;
  memcpy(place + p -> mypos * SUM_SIZE, x, n * sizeof(FLOAT));
  WMB;
  round[p -> mypos * CACHE_LINE_SIZE] = p -> round;

  for (i = 0; i < nthreads; i++) {
    for (spins = 0; round[i * CACHE_LINE_SIZE] < p -> round; spins++) {
      YIELDING;
      if (spins >= SPINS) YIELD_CPU;
    }
    MB;
    if (i == 0) memcpy(x, place, n * sizeof(FLOAT));
    else for (j = 0; j < n; j++) x[j] += place[i * SUM_SIZE + j];
  }
#endif
}

/* C := alpha * op(A) * B or alpha * A * op(B), added to C, by this thread */
static void multiply(worker_t *p, int transa, BLASLONG m, BLASLONG n, BLASLONG k, FLOAT alpha,
		     FLOAT *a, BLASLONG lda, FLOAT *b, BLASLONG ldb, FLOAT *c, BLASLONG ldc) {
  FLOAT factor[2] = { alpha, ZERO }, one[2] = { ONE, ZERO };

  if (m <= 0 || k <= 0) return;
#ifdef PARALLEL
  if (p -> panel -> nthreads > 1) {
    blas_arg_t args;
    args.m = m; args.n = n; args.k = k;
    args.a = a; args.lda = lda;
    args.b = b; args.ldb = ldb;
    args.c = c; args.ldc = ldc;
    args.alpha = factor;
    args.beta = NULL;
    args.nthreads = 1;
    args.common = NULL;
    (transa ? GEMM_CN : GEMM_NC)(&args, NULL, NULL, p -> sa, p -> sb, 0);
    return;
  }
#endif
  {
    blasint im = m, in = n, ik = k, ia = lda, ib = ldb, ic = ldc;
    GEMM(transa ? CTRANS : "N", transa ? "N" : CTRANS, &im, &in, &ik, factor, a, &ia, b, &ib, one, c, &ic);
  }
}

/* B := B * op(A) or op(A) * B with a triangular matrix A */
static void multiply_triangle(worker_t *p, int (*trmm)(blas_arg_t *, BLASLONG *, BLASLONG *, FLOAT *, FLOAT *, BLASLONG),
			      BLASLONG m, BLASLONG n, FLOAT *a, BLASLONG lda, FLOAT *b, BLASLONG ldb) {
  blas_arg_t args;

  args.m = m; args.n = n;
  args.a = a; args.lda = lda;
  args.b = b; args.ldb = ldb;
  args.alpha = NULL;
  args.beta = NULL;
#ifdef SMP
  args.nthreads = 1;
  args.common = NULL;
#endif
  trmm(&args, NULL, NULL, p -> sa, p -> sb, 0);
}

/* Copies the conjugate transpose of the m by n matrix A to B */
static void copy_transposed(BLASLONG m, BLASLONG n, FLOAT *a, BLASLONG lda, FLOAT *b, BLASLONG ldb) {
  BLASLONG i, j;

  for (j = 0; j < n; j++) {
    for (i = 0; i < m; i++) {
      b[(j + i * ldb) * COMPSIZE] = a[(i + j * lda) * COMPSIZE];
#ifdef COMPLEX
      b[(j + i * ldb) * COMPSIZE + 1] = -a[(i + j * lda) * COMPSIZE + 1];
#endif
    }
  }
}

/* The reflector for a column, as in xLARFG, from its first element alpha and the squared norm of the
 * rest.  The rest times factor is v.  Returns 0 if the squares are not safe from over- and underflow. */
static int get_reflector(const FLOAT *alpha, FLOAT squares, FLOAT *beta, FLOAT *tau, FLOAT *factor) {
  FLOAT difference, sum = squares + alpha[0] * alpha[0];

#ifdef COMPLEX
  sum += alpha[1] * alpha[1];
#endif
  if (!(squares >= ROOT(REAL_MIN) && sum <= REAL_MAX / 8)) return 0;

  *beta = alpha[0] >= ZERO ? -ROOT(sum) : ROOT(sum);
  difference = alpha[0] - *beta;
  tau[0] = -difference / *beta;
#ifndef COMPLEX
  factor[0] = ONE / difference;
#else
  sum = difference * difference + alpha[1] * alpha[1];
  tau[1] = -alpha[1] / *beta;
  factor[0] = difference / sum;
  factor[1] = -alpha[1] / sum;
#endif
  return 1;
}

/* Factorizes n < MAX_COLUMNS columns.  a points to the diagonal in the first thread, and to the first
 * of m rows in the other ones.  One product of the transposed matrix with column i gives the norm of the
 * column, the update of the columns behind it, and column i of T. */
static void factor_columns(worker_t *p, BLASLONG m, BLASLONG n, FLOAT *a, FLOAT *tau, FLOAT *t) {
  const BLASLONG lda = p -> panel -> lda;
  BLASLONG i, j, l, c;

  for (i = 0; i < n; i++) {
    const BLASLONG first = t ? 0 : i;		/* T needs the products with all columns */
    const BLASLONG below = p -> top ? m - i - 1 : m;
    FLOAT *diagonal = a + (i + i * lda) * COMPSIZE;
    FLOAT *x = p -> top ? diagonal + COMPSIZE : a + i * lda * COMPSIZE;
    FLOAT y[2 * MAX_COLUMNS * COMPSIZE];	/* the products and row i of the matrix */
    FLOAT *row = y + MAX_COLUMNS * COMPSIZE;
    FLOAT tau_i[2] = { ZERO, ZERO }, factor[2] = { ONE, ZERO }, beta;
    int finite = 1;

    memset(y, 0, sizeof(y));
    if (below > 0)
      PRODUCTS(below, n - first, x - (i - first) * lda * COMPSIZE, lda, x, y + first * COMPSIZE, p -> sb);
    if (p -> top)
      for (j = first; j < n; j++)
	for (c = 0; c < COMPSIZE; c++) row[j * COMPSIZE + c] = diagonal[(j - i) * lda * COMPSIZE + c];
    add_up(p, y, 2 * MAX_COLUMNS * COMPSIZE);

    for (j = first * COMPSIZE; j < n * COMPSIZE; j++) finite &= ABS(y[j]) <= REAL_MAX;
    if (finite && get_reflector(row + i * COMPSIZE, y[i * COMPSIZE], &beta, tau_i, factor)) {
      if (below > 0) SCALE(below, factor, x);
      if (p -> top)
	for (c = 0; c < COMPSIZE; c++) diagonal[c] = c == 0 ? beta : ZERO;
    } else {
      /* The first thread calls xLARFG for the whole column, and the products are calculated with v */
      if (p -> top) {
	blasint length = m - i + p -> others, one = 1;
	LARFG(&length, diagonal, length > 1 ? x : diagonal, &one, tau_i);
      }
      add_up(p, tau_i, COMPSIZE);
      memset(y, 0, MAX_COLUMNS * COMPSIZE * sizeof(FLOAT));
      if (below > 0)
	PRODUCTS(below, n - first, x - (i - first) * lda * COMPSIZE, lda, x, y + first * COMPSIZE, p -> sb);
      add_up(p, y, MAX_COLUMNS * COMPSIZE);
    }

    if (p -> top)
      for (c = 0; c < COMPSIZE; c++) tau[i * COMPSIZE + c] = tau_i[c];
    if (tau_i[0] == ZERO && tau_i[1] == ZERO) {
      if (t) memset(t + i * NB_MAX * COMPSIZE, 0, (i + 1) * COMPSIZE * sizeof(FLOAT));
      continue;
    }

    /* y := A**H * v */
    for (j = first; j < n; j++) {
#ifndef COMPLEX
      y[j] = row[j] + factor[0] * y[j];
#else
      const FLOAT re = y[2 * j], im = y[2 * j + 1];
      y[2 * j]     =  row[2 * j]     + factor[0] * re - factor[1] * im;
      y[2 * j + 1] = -row[2 * j + 1] + factor[0] * im + factor[1] * re;
#endif
    }

    /* A := A - conj(tau) * v * y**H for the columns behind column i */
    if (p -> top) {
      for (j = i + 1; j < n; j++) {
	FLOAT *a_ij = diagonal + (j - i) * lda * COMPSIZE;
#ifndef COMPLEX
	a_ij[0] -= tau_i[0] * y[j];
#else
	a_ij[0] -= tau_i[0] * y[2 * j] - tau_i[1] * y[2 * j + 1];
	a_ij[1] += tau_i[0] * y[2 * j + 1] + tau_i[1] * y[2 * j];
#endif
      }
    }
    if (i + 1 < n && below > 0)
      SUBTRACT(below, n - i - 1, tau_i, x, y + (i + 1) * COMPSIZE, x + lda * COMPSIZE, lda, p -> sb);

    /* Column i of T is -tau * T * (V**H * v) */
    if (t) {
      FLOAT *t_i = t + i * NB_MAX * COMPSIZE;
      for (j = 0; j < i; j++) {
	FLOAT s[2] = { ZERO, ZERO };
	for (l = j; l < i; l++) {
	  const FLOAT *t_jl = t + (j + l * NB_MAX) * COMPSIZE;
#ifndef COMPLEX
	  s[0] += t_jl[0] * y[l];
#else
	  s[0] += t_jl[0] * y[2 * l]     - t_jl[1] * y[2 * l + 1];
	  s[1] += t_jl[0] * y[2 * l + 1] + t_jl[1] * y[2 * l];
#endif
	}
#ifndef COMPLEX
	t_i[j] = -tau_i[0] * s[0];
#else
	t_i[2 * j]     = tau_i[1] * s[1] - tau_i[0] * s[0];
	t_i[2 * j + 1] = -tau_i[0] * s[1] - tau_i[1] * s[0];
#endif
      }
      for (c = 0; c < COMPSIZE; c++) t_i[i * COMPSIZE + c] = tau_i[c];
    }
  }
}

/* C := H**H * C for the n columns of C behind the k columns of V */
static void update(worker_t *p, BLASLONG m, BLASLONG n, BLASLONG k, FLOAT *v, FLOAT *t) {
  const BLASLONG lda = p -> panel -> lda, top = p -> top ? k : 0;
  FLOAT *c = v + k * lda * COMPSIZE, *w = p -> w;
  BLASLONG i, j;

  /* W := C**H * V * T */
  if (top) {
    copy_transposed(k, n, c, lda, w, n);
    multiply_triangle(p, TRMM_RNLU, n, k, v, lda, w, n);
  } else {
    memset(w, 0, n * k * COMPSIZE * sizeof(FLOAT));
  }
  multiply(p, 1, n, k, m - top, ONE, c + top * COMPSIZE, lda, v + top * COMPSIZE, lda, w, n);
  add_up(p, w, n * k * COMPSIZE);
  multiply_triangle(p, TRMM_RNUN, n, k, t, NB_MAX, w, n);

  /* C := C - V * W**H */
  multiply(p, 0, m - top, n, k, -ONE, v + top * COMPSIZE, lda, w, n, c + top * COMPSIZE, lda);
  if (top) {
    multiply_triangle(p, TRMM_RCLU, n, k, v, lda, w, n);
    for (j = 0; j < n; j++) {
      for (i = 0; i < k; i++) {
	c[(i + j * lda) * COMPSIZE] -= w[(j + i * n) * COMPSIZE];
#ifdef COMPLEX
	c[(i + j * lda) * COMPSIZE + 1] += w[(j + i * n) * COMPSIZE + 1];
#endif
      }
    }
  }
}

/* The block T12 = -T11 * (V1**H * V2) * T22 of T for n1 + n2 columns */
static void join_t(worker_t *p, BLASLONG m, BLASLONG n1, BLASLONG n2, FLOAT *a, FLOAT *t) {
  const BLASLONG lda = p -> panel -> lda, n = p -> top ? n1 + n2 : 0;
  FLOAT *a2 = a + n1 * lda * COMPSIZE, *w = p -> w;
  FLOAT *t12 = t + n1 * NB_MAX * COMPSIZE, *t22 = t12 + n1 * COMPSIZE;
  BLASLONG i, j;

  if (p -> top) {
    copy_transposed(n2, n1, a + n1 * COMPSIZE, lda, w, n1);
    multiply_triangle(p, TRMM_RNLU, n1, n2, a2 + n1 * COMPSIZE, lda, w, n1);
  } else {
    memset(w, 0, n1 * n2 * COMPSIZE * sizeof(FLOAT));
  }
  multiply(p, 1, n1, n2, m - n, ONE, a + n * COMPSIZE, lda, a2 + n * COMPSIZE, lda, w, n1);
  add_up(p, w, n1 * n2 * COMPSIZE);
  multiply_triangle(p, TRMM_LNUN, n1, n2, t, NB_MAX, w, n1);
  multiply_triangle(p, TRMM_RNUN, n1, n2, t22, NB_MAX, w, n1);
  for (j = 0; j < n2; j++)
    for (i = 0; i < n1 * COMPSIZE; i++)
      t12[i + j * NB_MAX * COMPSIZE] = -w[i + j * n1 * COMPSIZE];
}

/* Factorizes n <= NB_MAX columns.  t gets the factor T if need_t is set, and is workspace otherwise. */
static void factor_recursively(worker_t *p, BLASLONG m, BLASLONG n, FLOAT *a, FLOAT *tau, FLOAT *t, int need_t) {
  const BLASLONG leaf = p -> panel -> leaf, lda = p -> panel -> lda;
  BLASLONG n1, n2, top;

  if (n < 2 * leaf) {
    factor_columns(p, m, n, a, tau, need_t ? t : NULL);
    return;
  }

  n1 = n / 2 / leaf * leaf;
  n2 = n - n1;
  top = p -> top ? n1 : 0;
  factor_recursively(p, m, n1, a, tau, t, 1);
  update(p, m, n2, n1, a, t);
  factor_recursively(p, m - top, n2, a + (top + n1 * lda) * COMPSIZE, tau + n1 * COMPSIZE,
		     t + (n1 + n1 * NB_MAX) * COMPSIZE, need_t);
  if (need_t) join_t(p, m, n1, n2, a, t);
}

#ifdef PARALLEL
static int factor_rows(blas_arg_t *args, BLASLONG *range_m, BLASLONG *range_n, FLOAT *sa, FLOAT *sb, BLASLONG mypos) {
  panel_t *panel = (panel_t *)args -> a;
  worker_t worker;

  worker.panel = panel;
  worker.mypos = mypos;
  worker.round = 0;
  worker.top = mypos == 0;
  worker.others = panel -> m - range_n[1];
  worker.t = worker.top ? (FLOAT *)args -> b : sb;
  worker.w = sb + NB_MAX * NB_MAX * COMPSIZE;
  worker.sa = sa;
  worker.sb = worker.w + SUM_SIZE;
  factor_recursively(&worker, range_n[1] - range_n[0], panel -> n, panel -> a + range_n[0] * COMPSIZE,
		     panel -> tau, worker.t, panel -> need_t);
  return 0;
}
#endif

/* Factorizes a panel.  t gets the factor T if need_t is set.  shared is memory for all threads. */
static void factor_panel(panel_t *panel, FLOAT *t, FLOAT *sa, FLOAT *sb, FLOAT *shared) {
  worker_t worker;

  panel -> leaf = panel -> m * 8 * COMPSIZE * SIZE <= L1_SIZE ? 8 : 4;
#ifdef PARALLEL
  if (panel -> nthreads > 1) {
#ifdef DOUBLE
    int mode = BLAS_DOUBLE;
#else
    int mode = BLAS_SINGLE;
#endif
    const int nthreads = panel -> nthreads;
    BLASLONG range[MAX_CPU_NUMBER + 1], i;
    blas_queue_t queue[MAX_CPU_NUMBER];
    blas_arg_t args;

#ifdef COMPLEX
    mode |= BLAS_COMPLEX;
#else
    mode |= BLAS_REAL;
#endif
    panel -> sums = shared;
    panel -> round = (_Atomic BLASLONG *)(shared + 2 * nthreads * SUM_SIZE);
    args.a = panel;
    args.b = t;
    args.nthreads = nthreads;
    args.common = NULL;

    range[0] = 0;
    for (i = 0; i < nthreads; i++) {
      panel -> round[i * CACHE_LINE_SIZE] = 0;
      range[i + 1] = i == nthreads - 1 ? panel -> m : panel -> m * (i + 1) / nthreads / 8 * 8;
      queue[i].mode = mode;
      queue[i].routine = factor_rows;
      queue[i].args = &args;
      queue[i].range_m = NULL;
      queue[i].range_n = range + i;
      queue[i].sa = i == 0 ? sa : NULL;
      queue[i].sb = i == 0 ? sb : NULL;
      queue[i].next = i == nthreads - 1 ? NULL : &queue[i + 1];
    }
    exec_blas(nthreads, queue);
    return;
  }
#endif

  worker.panel = panel;
  worker.top = 1;
  worker.others = 0;
  worker.w = sb;
  worker.sa = sa;
  worker.sb = sb + SUM_SIZE;
  factor_recursively(&worker, panel -> m, panel -> n, panel -> a, panel -> tau, t, panel -> need_t);
}

/* The number of columns of a panel if rest columns are left */
static BLASLONG get_nb(BLASLONG rest) {
  if (rest <= NB_MAX) return rest;
  return rest < 1000 ? 32 : 64;
}

/* Returns the optimal LWORK in WORK(1).  A number that is not exact in FLOAT must not get smaller. */
static void set_size(FLOAT *work, blasint size) {
  work[0] = size;
  if ((blasint)work[0] < size) work[0] *= 1 + REAL_EPSILON;
#ifdef COMPLEX
  work[1] = ZERO;
#endif
}

#ifdef PARALLEL
/* The number of threads for a panel */
static int get_nthreads(BLASLONG m, BLASLONG n) {
  const BLASLONG shares = m * COMPSIZE * SIZE / MIN_SHARE;
  int nthreads;

  if (shares < 2 || n < 4) return 1;
  nthreads = MIN(num_cpu_avail(3), shares);
  /* The memory for the sums is one buffer */
  return MIN(nthreads, (int)(BUFFER_SIZE / (2 * SUM_SIZE * SIZE + CACHE_LINE_SIZE * sizeof(BLASLONG))));
}
#endif

OPENBLAS_EXPORT
void NAME(blasint *M, blasint *N, FLOAT *a, blasint *ldA, FLOAT *tau, FLOAT *work, blasint *lWork, blasint *Info) {
  const BLASLONG m = *M, n = *N, lda = *ldA, k = MIN(m, n);
  const int query = *lWork == -1;
  BLASLONG i, j;
  blasint info = 0, optimal, rows, columns, count, ldt = NB_MAX;
  FLOAT *buffer, *t, *sa, *sb, *shared = NULL;
  panel_t panel;

  PRINT_DEBUG_NAME;

  if (!query && (*lWork <= 0 || (m > 0 && *lWork < MAX(1, n)))) info = 7;
  if (lda < MAX(1, m)) info = 4;
  if (n < 0) info = 2;
  if (m < 0) info = 1;
  if (info) {
    BLASFUNC(xerbla)(ERROR_NAME, &info, sizeof(ERROR_NAME) - 1);
    *Info = -info;
    return;
  }

  *Info = 0;
  optimal = k == 0 ? 1 : n * get_nb(k);
  set_size(work, optimal);
  if (query || k == 0) return;

  buffer = (FLOAT *)blas_memory_alloc(0);
  sa = (FLOAT *)((BLASLONG)buffer + GEMM_OFFSET_A);
  sb = (FLOAT *)(((BLASLONG)sa + ((GEMM_P * GEMM_Q * COMPSIZE * SIZE + GEMM_ALIGN) & ~GEMM_ALIGN)) + GEMM_OFFSET_B);
  /* sb needs far less than its GEMM_R columns here */
  t = sb;
  sb += NB_MAX * NB_MAX * COMPSIZE;

  for (i = 0; i < k; i += panel.n) {
    panel.m = m - i;
    panel.n = get_nb(k - i);
    panel.a = a + (i + i * lda) * COMPSIZE;
    panel.lda = lda;
    panel.tau = tau + i * COMPSIZE;
    panel.need_t = i + panel.n < n;
#ifdef PARALLEL
    panel.nthreads = get_nthreads(panel.m, panel.n);
    if (panel.nthreads > 1 && !shared) shared = (FLOAT *)blas_memory_alloc(0);
#endif
    factor_panel(&panel, t, sa, sb, shared);

    /* Update the columns behind the panel, as many at once as there is workspace for */
    rows = m - i;
    columns = panel.n;
    for (j = i + panel.n; j < n; j += count) {
      count = MIN(n - j, *lWork / panel.n);
      LARFB("L", CTRANS, "F", "C", &rows, &count, &columns, panel.a, ldA, t, &ldt,
	    a + (i + j * lda) * COMPSIZE, ldA, work, &count);
    }
  }

  if (shared) blas_memory_free(shared);
  blas_memory_free(buffer);

  set_size(work, optimal);
}
