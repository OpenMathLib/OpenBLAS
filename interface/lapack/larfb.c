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

/* xLARFB: applies a block reflector H = I - V * T * V**H, or H**H, to C from either side.
 *
 * With one thread, or if C has few columns (SIDE = 'L') or rows (SIDE = 'R'), larfb_blas()
 * takes the steps of the reference implementation, with calls of xGEMM and xTRMM.
 *
 * With several threads larfb_parallel() works on the packed operands of the GEMM kernels.  V is
 * packed once for all threads, with the zeros and ones of its triangle.  The columns (rows) of
 * C are independent of each other, so they are divided among the threads, and each thread
 * takes its share in panels that get both steps
 *     W := C**H * V * S,  C := C - V * W**H    for SIDE = 'L',
 *     W := C * V * S,     C := C - W * V**H    for SIDE = 'R'
 * while they are in its cache.  S is T or T**H. */

#include <stdio.h>
#include <string.h>
#include "common.h"

#if defined(COMPLEX) && defined(DOUBLE)
#define GEMM	BLASFUNC(zgemm)
#define TRMM	BLASFUNC(ztrmm)
#elif defined(COMPLEX)
#define GEMM	BLASFUNC(cgemm)
#define TRMM	BLASFUNC(ctrmm)
#elif defined(DOUBLE)
#define GEMM	BLASFUNC(dgemm)
#define TRMM	BLASFUNC(dtrmm)
#else
#define GEMM	BLASFUNC(sgemm)
#define TRMM	BLASFUNC(strmm)
#endif

typedef struct {
  int right;		/* SIDE = 'R' */
  int tconj;		/* S = T**H, else S = T */
  int backward;		/* DIRECT = 'B': the triangle of V is at its end and T is lower triangular */
  int rowwise;		/* STOREV = 'R': V**H is stored and not V */
  blasint m, k;		/* V is m by k */
  blasint n;		/* C is m by n (SIDE = 'L') or n by m (SIDE = 'R') */
  blasint ldv, ldt, ldc, ldw;
  FLOAT *v, *t, *c, *w;
#ifdef SMP
  BLASLONG chunk;	/* the rows of V outside its triangle are packed in chunks of this many */
  BLASLONG chunks;	/* the number of chunks; chunk 0 is the triangle */
  BLASLONG panel;	/* the number of columns (rows) of C in a panel */
  FLOAT *v_inner;	/* the packed V for the products with C */
  FLOAT *v_outer;	/* the packed V for the updates of C */
  FLOAT *s;		/* the packed S */
#endif
} larfb_t;

static void larfb_blas(larfb_t *p) {
  char *side = "R", *noconj = "N", *conj = "C";
  char *uplo_v = p -> backward != p -> rowwise ? "U" : "L", *uplo_t = p -> backward ? "L" : "U";
  char *trans_v = p -> rowwise ? conj : noconj, *trans_vh = p -> rowwise ? noconj : conj;
  const BLASLONG ldv = p -> ldv, ldc = p -> ldc, ldw = p -> ldw, n = p -> n, k = p -> k;
  blasint rest = p -> m - p -> k;
  FLOAT one[2] = { ONE, ZERO }, minus_one[2] = { -ONE, ZERO };
  FLOAT *w = p -> w;
  FLOAT *v1 = p -> v, *v2 = p -> v;	/* the triangle of V and the rest */
  FLOAT *c1 = p -> c, *c2 = p -> c;	/* the parts of C that belong to them */
  BLASLONG i, j;

  if (p -> backward) {
    v1 += rest * (p -> rowwise ? ldv : 1) * COMPSIZE;
    c1 += rest * (p -> right ? ldc : 1) * COMPSIZE;
  } else {
    v2 += k * (p -> rowwise ? ldv : 1) * COMPSIZE;
    c2 += k * (p -> right ? ldc : 1) * COMPSIZE;
  }

  /* W := C**H * V or W := C * V */
  if (p -> right) {
    for (j = 0; j < k; j++)
      COPY_K(n, c1 + j * ldc * COMPSIZE, 1, w + j * ldw * COMPSIZE, 1);
  } else {
    for (j = 0; j < k; j++) {
      for (i = 0; i < n; i++) {
	w[(i + j * ldw) * COMPSIZE] = c1[(j + i * ldc) * COMPSIZE];
#ifdef COMPLEX
	w[(i + j * ldw) * COMPSIZE + 1] = -c1[(j + i * ldc) * COMPSIZE + 1];
#endif
      }
    }
  }
  TRMM(side, uplo_v, trans_v, "U", &p -> n, &p -> k, one, v1, &p -> ldv, w, &p -> ldw);
  if (rest > 0)
    GEMM(p -> right ? noconj : conj, trans_v, &p -> n, &p -> k, &rest, one, c2, &p -> ldc, v2, &p -> ldv, one, w, &p -> ldw);

  /* W := W * S */
  TRMM(side, uplo_t, p -> tconj ? conj : noconj, "N", &p -> n, &p -> k, one, p -> t, &p -> ldt, w, &p -> ldw);

  /* C := C - V * W**H or C := C - W * V**H */
  if (rest > 0) {
    if (p -> right)
      GEMM(noconj, trans_vh, &p -> n, &rest, &p -> k, minus_one, w, &p -> ldw, v2, &p -> ldv, one, c2, &p -> ldc);
    else
      GEMM(trans_v, conj, &rest, &p -> n, &p -> k, minus_one, v2, &p -> ldv, w, &p -> ldw, one, c2, &p -> ldc);
  }
  TRMM(side, uplo_v, trans_vh, "U", &p -> n, &p -> k, one, v1, &p -> ldv, w, &p -> ldw);
  if (p -> right) {
    for (j = 0; j < k; j++)
      for (i = 0; i < n * COMPSIZE; i++)
	c1[i + j * ldc * COMPSIZE] -= w[i + j * ldw * COMPSIZE];
  } else {
    for (j = 0; j < k; j++) {
      for (i = 0; i < n; i++) {
	c1[(j + i * ldc) * COMPSIZE] -= w[(i + j * ldw) * COMPSIZE];
#ifdef COMPLEX
	c1[(j + i * ldc) * COMPSIZE + 1] += w[(i + j * ldw) * COMPSIZE + 1];
#endif
      }
    }
  }
}

#ifdef SMP

#ifndef SMP_THRESHOLD_MIN
#define SMP_THRESHOLD_MIN 65536.0
#endif
#ifndef GEMM_MULTITHREAD_THRESHOLD
#define GEMM_MULTITHREAD_THRESHOLD 4
#endif

/* These values were chosen by timing DLARFB on x86_64 with 4 to 32 threads. */

/* The number of columns or rows of C in a panel.  32 and 128 are as fast for a large C, but a
 * larger panel leaves less to divide if C is small. */
#define PANEL 64
/* The number of rows of V in a chunk.  With GEMM_Q rows, a V of a few hundred rows has too few
 * chunks for its packing to be divided among many threads. */
#define CHUNK 128
/* The least number of columns or rows of C for a thread */
#define MIN_SHARE 8

#define ROUND_UP(N)	(((N) + GEMM_UNROLL_M - 1) / GEMM_UNROLL_M * GEMM_UNROLL_M)

#ifndef COMPLEX
#define KERNEL(CONJ, M, N, K, ALPHA, SA, SB, C, LDC)	GEMM_KERNEL_N(M, N, K, ALPHA, SA, SB, C, LDC)
#else
#define KERNEL(CONJ, M, N, K, ALPHA, SA, SB, C, LDC)	GEMM_KERNEL_ ## CONJ(M, N, K, ALPHA, ZERO, SA, SB, C, LDC)
#endif

/* The number of rows of V in a chunk, the first one of them and the place of the chunk in the packed V */
static BLASLONG get_chunk(larfb_t *p, BLASLONG i, BLASLONG *row, BLASLONG *place) {
  BLASLONG rest = p -> m - p -> k;

  if (i == 0) {
    *row = p -> backward ? rest : 0;
    *place = 0;
    return p -> k;
  }
  i = (i - 1) * p -> chunk;
  *row = p -> backward ? i : i + p -> k;
  *place = (i + p -> k) * p -> k * COMPSIZE;
  return MIN(rest - i, p -> chunk);
}

/* Packs the chunks range_n[0], ..., range_n[1] - 1 of V */
static int pack_v(blas_arg_t *args, BLASLONG *range_m, BLASLONG *range_n, FLOAT *sa, FLOAT *sb, BLASLONG mypos) {
  larfb_t *p = (larfb_t *)args -> a;
  const BLASLONG k = p -> k;
  BLASLONG chunk, m, i, j, row, place, ldv;
  FLOAT *v;

  for (chunk = range_n[0]; chunk < range_n[1]; chunk++) {
    m = get_chunk(p, chunk, &row, &place);
    ldv = p -> ldv;
    v = p -> v + row * (p -> rowwise ? ldv : 1) * COMPSIZE;

    if (chunk == 0) {
      /* Row i and column j of the stored triangle */
      const int upper = p -> backward != p -> rowwise;
      for (j = 0; j < k; j++) {
	for (i = 0; i < k; i++) {
	  const int stored = upper ? i < j : i > j;
	  sb[(i + j * k) * COMPSIZE] = stored ? v[(i + j * ldv) * COMPSIZE] : i == j ? ONE : ZERO;
#ifdef COMPLEX
	  sb[(i + j * k) * COMPSIZE + 1] = stored ? v[(i + j * ldv) * COMPSIZE + 1] : ZERO;
#endif
	}
      }
      v = sb;
      ldv = k;
    }

    if (p -> rowwise) {
      GEMM_OTCOPY(m, k, v, ldv, p -> v_inner + place);
      if (p -> right)
	GEMM_ONCOPY(k, m, v, ldv, p -> v_outer + place);
      else
	GEMM_INCOPY(k, m, v, ldv, p -> v_outer + place);
    } else {
      GEMM_ONCOPY(m, k, v, ldv, p -> v_inner + place);
      if (p -> right)
	GEMM_OTCOPY(k, m, v, ldv, p -> v_outer + place);
      else
	GEMM_ITCOPY(k, m, v, ldv, p -> v_outer + place);
    }
  }
  return 0;
}

/* Packs S with the zeros of its triangle */
static void pack_s(larfb_t *p, FLOAT *buffer) {
  const BLASLONG k = p -> k;
  BLASLONG i, j;

  for (j = 0; j < k; j++) {
    for (i = 0; i < k; i++) {
      const int stored = p -> backward ? i >= j : i <= j;
      const FLOAT *t = p -> t + (i + j * p -> ldt) * COMPSIZE;
      FLOAT *s = buffer + (p -> tconj ? j + i * k : i + j * k) * COMPSIZE;
      s[0] = stored ? t[0] : ZERO;
#ifdef COMPLEX
      s[1] = !stored ? ZERO : p -> tconj ? -t[1] : t[1];
#endif
    }
  }
  GEMM_ONCOPY(k, k, buffer, k, p -> s);
}

/* Applies H to the columns (SIDE = 'L') or rows (SIDE = 'R') range_n[0], ..., range_n[1] - 1 of C */
static int apply(blas_arg_t *args, BLASLONG *range_m, BLASLONG *range_n, FLOAT *sa, FLOAT *sb, BLASLONG mypos) {
  larfb_t *p = (larfb_t *)args -> a;
  const BLASLONG k = p -> k, ldc = p -> ldc;
  BLASLONG i, j, n, m, row, place;
  FLOAT *w = sb, *ws = sb + p -> panel * k * COMPSIZE;
  FLOAT *c;

  for (j = range_n[0]; j < range_n[1]; j += n) {
    n = MIN(range_n[1] - j, p -> panel);
    c = p -> c + j * (p -> right ? 1 : ldc) * COMPSIZE;

    /* W := C**H * V or W := C * V */
    memset(w, 0, n * k * COMPSIZE * sizeof(FLOAT));
    for (i = 0; i < p -> chunks; i++) {
      m = get_chunk(p, i, &row, &place);
      if (p -> right) {
	GEMM_ITCOPY(m, n, c + row * ldc * COMPSIZE, ldc, sa);
	if (p -> rowwise)
	  KERNEL(R, n, k, m, ONE, sa, p -> v_inner + place, w, n);
	else
	  KERNEL(N, n, k, m, ONE, sa, p -> v_inner + place, w, n);
      } else {
	GEMM_INCOPY(m, n, c + row * COMPSIZE, ldc, sa);
	if (p -> rowwise)
	  KERNEL(B, n, k, m, ONE, sa, p -> v_inner + place, w, n);
	else
	  KERNEL(L, n, k, m, ONE, sa, p -> v_inner + place, w, n);
      }
    }

    /* W := W * S */
    memset(ws, 0, n * k * COMPSIZE * sizeof(FLOAT));
    GEMM_ITCOPY(k, n, w, n, sa);
    KERNEL(N, n, k, k, ONE, sa, p -> s, ws, n);

    /* C := C - V * W**H or C := C - W * V**H */
    if (p -> right)
      GEMM_ITCOPY(k, n, ws, n, sa);
    else
      GEMM_OTCOPY(k, n, ws, n, sa);
    for (i = 0; i < p -> chunks; i++) {
      m = get_chunk(p, i, &row, &place);
      if (p -> right) {
	if (p -> rowwise)
	  KERNEL(N, n, m, k, -ONE, sa, p -> v_outer + place, c + row * ldc * COMPSIZE, ldc);
	else
	  KERNEL(R, n, m, k, -ONE, sa, p -> v_outer + place, c + row * ldc * COMPSIZE, ldc);
      } else {
	if (p -> rowwise)
	  KERNEL(B, m, n, k, -ONE, p -> v_outer + place, sa, c + row * COMPSIZE, ldc);
	else
	  KERNEL(R, m, n, k, -ONE, p -> v_outer + place, sa, c + row * COMPSIZE, ldc);
      }
    }
  }
  return 0;
}

static void larfb_parallel(larfb_t *p, int nthreads) {
#ifdef DOUBLE
  int mode = BLAS_DOUBLE;
#else
  int mode = BLAS_SINGLE;
#endif
  const BLASLONG size_v = ((BLASLONG)p -> m * p -> k * COMPSIZE * SIZE + GEMM_ALIGN) & ~GEMM_ALIGN;
  blas_arg_t args;
  FLOAT *shared, *buffer, *sa, *sb;

#ifdef COMPLEX
  mode |= BLAS_COMPLEX;
#else
  mode |= BLAS_REAL;
#endif

  p -> chunk = MIN(ROUND_UP(CHUNK), GEMM_Q);
  p -> chunks = 1 + (p -> m - p -> k + p -> chunk - 1) / p -> chunk;
  p -> panel = MIN(ROUND_UP(PANEL), GEMM_P);

  shared = (FLOAT *)blas_memory_alloc(0);
  buffer = (FLOAT *)blas_memory_alloc(0);
  sa = (FLOAT *)((BLASLONG)buffer + GEMM_OFFSET_A);
  sb = (FLOAT *)(((BLASLONG)sa + ((GEMM_P * GEMM_Q * COMPSIZE * SIZE + GEMM_ALIGN) & ~GEMM_ALIGN)) + GEMM_OFFSET_B);
  p -> v_inner = shared;
  p -> v_outer = (FLOAT *)((BLASLONG)p -> v_inner + size_v);
  p -> s = (FLOAT *)((BLASLONG)p -> v_outer + size_v);

  args.a = (void *)p;
  args.common = NULL;
  args.nthreads = nthreads;

  pack_s(p, sb);

  args.n = p -> chunks;
  gemm_thread_n(mode, &args, NULL, NULL, pack_v, sa, sb, nthreads);

  args.n = p -> n;
  gemm_thread_n(mode, &args, NULL, NULL, apply, sa, sb, nthreads);

  blas_memory_free(buffer);
  blas_memory_free(shared);
}

#if defined(ARCH_ARM64) && defined(DYNAMIC_ARCH)
extern char *gotoblas_corename(void);
#endif

/* xGEMM has kernels for SME, which only larfb_blas() gets */
static int have_sme(void) {
#if defined(ARCH_ARM64) && defined(DYNAMIC_ARCH)
  return strcmp(gotoblas_corename(), "armv9sme") == 0 || strcmp(gotoblas_corename(), "vortexm4") == 0;
#elif defined(ARCH_ARM64) && defined(USE_SGEMM_KERNEL_DIRECT)
  return 1;
#else
  return 0;
#endif
}

/* The number of threads for larfb_parallel(), 1 if larfb_blas() is to be used */
static int get_nthreads(larfb_t *p) {
  /* The work of the two products, in units of the least that GEMM gives to a thread */
  const double work = 2. * p -> m * p -> n * p -> k / (SMP_THRESHOLD_MIN * (double)GEMM_MULTITHREAD_THRESHOLD);
  /* The size of the packed V and S in bytes */
  const double size = (2. * p -> m + p -> k) * p -> k * COMPSIZE * SIZE + 2. * GEMM_ALIGN;
  int nthreads;

  if (work < 2. || p -> n < MAX(2 * p -> k, PANEL)) return 1;
  /* The rows of a wide C are far apart in memory: dividing its columns, as GEMM does, is as good */
  if (p -> right && p -> m > 2 * p -> n) return 1;
  if (p -> k > MIN(GEMM_P, GEMM_Q) || size > BUFFER_SIZE) return 1;
  nthreads = num_cpu_avail(3);
  if (nthreads == 1 || have_sme()) return 1;
  if (nthreads > work) nthreads = work;
  return MIN(nthreads, p -> n / MIN_SHARE);
}
#endif

OPENBLAS_EXPORT
void NAME(char *SIDE, char *TRANS, char *DIRECT, char *STOREV, blasint *M, blasint *N, blasint *K,
	  FLOAT *v, blasint *ldV, FLOAT *t, blasint *ldT, FLOAT *c, blasint *ldC, FLOAT *work, blasint *ldWORK) {
  char side = *SIDE, trans = *TRANS, direct = *DIRECT, storev = *STOREV;
  larfb_t p;
#ifdef SMP
  int nthreads;
#endif

  PRINT_DEBUG_NAME;

  if (*M <= 0 || *N <= 0 || *K <= 0) return;

  TOUPPER(side);
  TOUPPER(trans);
  TOUPPER(direct);
  TOUPPER(storev);

  p.right = side == 'R';
  p.tconj = (trans == 'N') != p.right;
  p.backward = direct == 'B';
  p.rowwise = storev == 'R';
  p.m = p.right ? *N : *M;
  p.n = p.right ? *M : *N;
  p.k = *K;
  p.v = v;
  p.ldv = *ldV;
  p.t = t;
  p.ldt = *ldT;
  p.c = c;
  p.ldc = *ldC;
  p.w = work;
  p.ldw = *ldWORK;

#ifdef SMP
  nthreads = get_nthreads(&p);
  if (nthreads > 1) {
    larfb_parallel(&p, nthreads);
    return;
  }
#endif
  larfb_blas(&p);
}
