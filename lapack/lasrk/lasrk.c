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

/*
 * LASRK applies K <= LASRK_MAX sweeps of plane rotations from the right to a
 * real matrix A with M rows.
 *
 * Sweep i consists of the rotations of the columns j and j + 1 of A, for
 * j = first[i] ... last[i] - 1 in this order. The cosine and the sine are
 * r[0] and r[1] with r = rot + 2 * ((i + j) * ldr + i). The result is the one of
 * K calls of xLASR with SIDE = 'R', PIVOT = 'V' and DIRECT = 'F'. For sweeps in
 * the other direction, the caller passes the last column and a negative LDA.
 * SA is the work space, half of a buffer from blas_memory_alloc.
 *
 * Each sweep can follow the one before it at a distance of one column. So all K
 * sweeps move over a block of rows together, and only K + 1 columns are in use
 * at a time. These are kept in a small buffer that stays in the cache, and A is
 * read and written once instead of K times. See F. G. Van Zee, R. A. van de
 * Geijn, G. Quintana-Orti, Restructuring the tridiagonal and bidiagonal QR
 * algorithms for performance, ACM Trans. Math. Softw. 40 (2014).
 */

#include "common.h"

/* Rows in a block: 1 KB of each column, so that LASRK_MAX + 1 columns take 33 KB. */
#define ROWS (1024 / (BLASLONG)sizeof(FLOAT))

/* Rotations times rows from which two or more threads were faster in measurements. */
#define LASRK_THREAD_MIN 100000.0

static int inner(blas_arg_t *args, BLASLONG *range_m, BLASLONG *range_n, FLOAT *sa, FLOAT *sb, BLASLONG mypos) {
  BLASLONG m_from = 0, m_to = args -> m, n = args -> n, k = args -> k, lda = args -> lda, ldr = args -> ldb;
  BLASLONG is, mi, rows, i, j;
  unsigned int *active = (unsigned int *)args -> c, set;
  FLOAT *a, *r, *x, *y, *next, *end = sa + (k + 1) * ROWS;

  if (range_m) {
    m_from = range_m[0];
    m_to   = range_m[1];
  }

  for (is = m_from; is < m_to; is += mi) {
    mi = MIN(m_to - is, ROWS);
    a  = (FLOAT *)args -> a + is;

    /* Fill up the last vector with zeros, because the kernels are slow for incomplete ones. */
    rows = (mi + 15) & ~(BLASLONG)15;
    for (x = sa; x < end; x += ROWS)
      for (i = mi; i < rows; i++) x[i] = ZERO;

    /* Column j comes in at NEXT, and then sweep i rotates columns j - i - 1 and j - i. Column j - k is ready. */
    COPY_K(mi, a, 1, sa, 1);
    for (j = 1, next = sa + ROWS; j < n + k; j++) {
      if (j < n) COPY_K(mi, a + j * lda, 1, next, 1);
      r = (FLOAT *)args -> b + 2 * (j - 1) * ldr;
      for (set = active[j - 1], y = next; set; set >>= 1, y = x, r += 2) {
	x = (y == sa ? end : y) - ROWS;
	if ((set & 1) && (r[0] != ONE || r[1] != ZERO)) ROT_K(rows, x, 1, y, 1, r[0], r[1]);
      }
      next += ROWS;
      if (next == end) next = sa;
      if (j >= k) COPY_K(mi, next, 1, a + (j - k) * lda, 1);
    }
  }
  return 0;
}

int CNAME(BLASLONG m, BLASLONG k, BLASLONG *first, BLASLONG *last, FLOAT *rot, BLASLONG ldr,
	  FLOAT *a, BLASLONG lda, FLOAT *sa) {
  blas_arg_t args;
  BLASLONG i, j, lo = first[0], hi = last[0], work = 0;
  unsigned int *active = (unsigned int *)(sa + (LASRK_MAX + 1) * ROWS);

  for (i = 0; i < k; i++) {
    lo = MIN(lo, first[i]);
    hi = MAX(hi, last[i]);
    work += last[i] - first[i];
  }

  /* Bit i of ACTIVE[j] is set if sweep i has a rotation of the columns j - i and j - i + 1, counted from LO. */
  memset(active, 0, (hi - lo + k) * sizeof(unsigned int));
  for (i = 0; i < k; i++)
    for (j = first[i] - lo + i; j < last[i] - lo + i; j++) active[j] |= 1U << i;

  args.a   = (void *)(a + lo * lda);
  args.lda = lda;
  args.b   = (void *)(rot + 2 * lo * ldr);
  args.ldb = ldr;
  args.c   = (void *)active;
  args.m   = m;
  args.n   = hi - lo + 1;
  args.k   = k;

#ifdef SMP
  args.nthreads = 1;
  if ((double)work * m > LASRK_THREAD_MIN) args.nthreads = num_cpu_avail(4);
  if (args.nthreads > 1) {
    blas_queue_t queue[MAX_CPU_NUMBER];
    BLASLONG range[MAX_CPU_NUMBER + 1], width, num_cpu = 0;

    range[0] = 0;
    while (range[num_cpu] < m) {
      width = blas_quickdivide(m - range[num_cpu] + args.nthreads - num_cpu - 1, args.nthreads - num_cpu);
      width = (width + 15) & ~(BLASLONG)15;
      range[num_cpu + 1] = MIN(range[num_cpu] + width, m);
#ifdef DOUBLE
      queue[num_cpu].mode    = BLAS_DOUBLE | BLAS_REAL;
#else
      queue[num_cpu].mode    = BLAS_SINGLE | BLAS_REAL;
#endif
      queue[num_cpu].routine = inner;
      queue[num_cpu].args    = &args;
      queue[num_cpu].range_m = &range[num_cpu];
      queue[num_cpu].range_n = NULL;
      queue[num_cpu].sa      = NULL;
      queue[num_cpu].sb      = NULL;
      queue[num_cpu].next    = &queue[num_cpu + 1];
      num_cpu ++;
    }
    queue[0].sa = sa;
    queue[num_cpu - 1].next = NULL;
    exec_blas(num_cpu, queue);
  } else
#endif
    inner(&args, NULL, NULL, sa, NULL, 0);

  return 0;
}
