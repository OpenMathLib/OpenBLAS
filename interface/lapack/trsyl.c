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

/* xTRSYL: solves op(A) * X + isgn * X * op(B) = scale * C for upper (quasi-)triangular A and B.
 *
 * The reference implementation calculates the elements of X one after the other (up to 2 x 2 of them at once
 * if the diagonal blocks of A and B are not single numbers), each with dot products.  Here the larger dimension
 * of X is halved until both are at most NB.  One xGEMM between the two halves does most of the work.  With
 * op(A) = A, for example,
 *
 *   ( A11 A12 ) ( X1 )        ( X1 )     ( C1 )
 *   (     A22 ) ( X2 ) + isgn ( X2 ) B = ( C2 )
 *
 * gives X2 from A22 * X2 + isgn * X2 * B = C2 first and then X1 from A11 * X1 + isgn * X1 * B = C1 - A12 * X2.
 *
 * If an element of X could overflow, the whole of C is scaled, as in the reference implementation.  Here this
 * also happens if only the products of X with A and B could overflow. */

#include <float.h>
#include <math.h>
#include "common.h"

#if defined(COMPLEX) && defined(DOUBLE)
#define ERROR_NAME "ZTRSYL"
#define GEMM	BLASFUNC(zgemm)
#define GEMV	BLASFUNC(zgemv)
#define LADIV	BLASFUNC(dladiv)
#elif defined(COMPLEX)
#define ERROR_NAME "CTRSYL"
#define GEMM	BLASFUNC(cgemm)
#define GEMV	BLASFUNC(cgemv)
#define LADIV	BLASFUNC(sladiv)
#elif defined(DOUBLE)
#define ERROR_NAME "DTRSYL"
#define GEMM	BLASFUNC(dgemm)
#define GEMV	BLASFUNC(dgemv)
#define LALN2	BLASFUNC(dlaln2)
#define LASY2	BLASFUNC(dlasy2)
#else
#define ERROR_NAME "STRSYL"
#define GEMM	BLASFUNC(sgemm)
#define GEMV	BLASFUNC(sgemv)
#define LALN2	BLASFUNC(slaln2)
#define LASY2	BLASFUNC(slasy2)
#endif

#ifdef DOUBLE
#define SCAL_REAL	BLASFUNC(dscal)
#define REAL_EPSILON	DBL_EPSILON
#define REAL_MIN	DBL_MIN
#define REAL_MAX	DBL_MAX
#define LARGE		1e90
#else
#define SCAL_REAL	BLASFUNC(sscal)
#define REAL_EPSILON	FLT_EPSILON
#define REAL_MIN	FLT_MIN
#define REAL_MAX	FLT_MAX
#define LARGE		1e12f
#endif

#ifdef COMPLEX
#define CTRANS "C"
#else
#define CTRANS "T"
#endif

#define NB 24

#ifdef COMPLEX
extern void LADIV(FLOAT *, FLOAT *, FLOAT *, FLOAT *, FLOAT *, FLOAT *);
#else
extern void LALN2(blasint *, blasint *, blasint *, FLOAT *, FLOAT *, FLOAT *, blasint *, FLOAT *, FLOAT *, FLOAT *,
		  blasint *, FLOAT *, FLOAT *, FLOAT *, blasint *, FLOAT *, FLOAT *, blasint *);
extern void LASY2(blasint *, blasint *, blasint *, blasint *, blasint *, FLOAT *, blasint *, FLOAT *, blasint *,
		  FLOAT *, blasint *, FLOAT *, FLOAT *, blasint *, FLOAT *, blasint *);
#endif

typedef struct {
  FLOAT *a, *b, *c;
  blasint m, n, lda, ldb, ldc, isgn, info;
  int transa, transb;
  FLOAT smin, limit, scale;
} equation;

#define A(i, j) (eq->a + ((i) + (j) * (BLASLONG)eq->lda) * COMPSIZE)
#define B(i, j) (eq->b + ((i) + (j) * (BLASLONG)eq->ldb) * COMPSIZE)
#define C(i, j) (eq->c + ((i) + (j) * (BLASLONG)eq->ldc) * COMPSIZE)

/* Multiplies all of C, solved or not, by factor */
static void scale_all(equation *eq, FLOAT factor) {
  blasint length = eq->m * COMPSIZE, inc = 1;
  BLASLONG j;

  if (factor == ONE) return;
  for (j = 0; j < eq->n; j++) SCAL_REAL(&length, &factor, C(0, j), &inc);
  eq->scale *= factor;
}

#ifndef COMPLEX

/* Is there a diagonal block of two rows that starts in row i? */
#define IS_PAIR(x, i) (*x((i) + 1, i) != ZERO)

/* Solves t(0:n-1,0:n-1) * x = t(0:n-1,n) for n = 2 or 4 by Gaussian elimination with partial pivoting.
 * Returns 0 if the determinant is at most (size / 32)**n or the solution is not below limit. */
static inline int eliminate(int n, FLOAT t[4][5], FLOAT size, FLOAT limit, FLOAT *x) {
  const FLOAT inverse_size = 32 / size;
  FLOAT *row[4], inverse[4], determinant = ONE, largest = ZERO;
  int i, j, k;

  for (i = 0; i < n; i++) row[i] = t[i];

  for (k = 0; k < n; k++) {
    FLOAT *pivot, pivot_size = fabs(row[k][k]);
    int p = k;

    for (i = k + 1; i < n; i++) {
      const FLOAT y = fabs(row[i][k]);
      if (y > pivot_size) {
	pivot_size = y;
	p = i;
      }
    }
    pivot = row[p];
    row[p] = row[k];
    row[k] = pivot;
    determinant *= pivot_size * inverse_size;
    inverse[k] = ONE / pivot[k];
    for (i = k + 1; i < n; i++) {
      const FLOAT factor = row[i][k] * inverse[k];
      for (j = k + 1; j <= n; j++) row[i][j] -= factor * pivot[j];
    }
  }

  for (k = n - 1; k >= 0; k--) {
    FLOAT y = row[k][n];
    for (j = k + 1; j < n; j++) y -= row[k][j] * x[j];
    x[k] = y * inverse[k];
    largest += fabs(x[k]);
  }
  return determinant > ONE && largest < limit;
}

/* LALN2 and LASY2 have found a solution x for a right-hand side that is multiplied by factor */
static void scale_solution(equation *eq, FLOAT factor, int n, FLOAT *x) {
  FLOAT largest = ZERO;
  int i;

  for (i = 0; i < n; i++) largest = MAX(largest, fabs(x[i]));
  if (largest > eq->limit) {
    const FLOAT f = MIN(eq->limit, ONE) / largest;
    for (i = 0; i < n; i++) x[i] *= f;
    factor *= f;
  }
  scale_all(eq, factor);
}

/* Calculates the rows x columns elements of X from (k, l) on, which belong to one diagonal block of A and of B.
 * Equations far from singular are solved here, all others in the same way as in the reference implementation. */
static void diagonal_block(equation *eq, BLASLONG k, int rows, BLASLONG l, int columns) {
  const FLOAT sign = eq->isgn;
  FLOAT *a = A(k, k), *b = B(l, l), *c = C(k, l), t[4][5], v[4], x[4], factor = ONE, norm, one = ONE, zero = ZERO, w;
  const BLASLONG ldc = eq->ldc;
  blasint no = 0, yes = 1, one_column = 1, two = 2, n1 = rows, n2 = columns, info = 0;
  /* The elements beside the diagonal of op(A) and isgn * op(B) */
  FLOAT a12 = ZERO, a21 = ZERO, b12 = ZERO, b21 = ZERO, size, limit;

  size = MAX(fabs(a[0]), fabs(b[0]));
  if (rows == 2) {
    a12 = a[eq->transa ? 1 : eq->lda];
    a21 = a[eq->transa ? eq->lda : 1];
    size = MAX(size, fabs(a[1 + eq->lda]));
    size = MAX(size, MAX(fabs(a12), fabs(a21)));
  }
  if (columns == 2) {
    b12 = sign * b[eq->transb ? 1 : eq->ldb];
    b21 = sign * b[eq->transb ? eq->ldb : 1];
    size = MAX(size, fabs(b[1 + eq->ldb]));
    size = MAX(size, MAX(fabs(b12), fabs(b21)));
  }
  size = MAX(size, 2048 * eq->smin);
  limit = MIN(eq->limit, LARGE);

  if (rows == 1 && columns == 1) {
    FLOAT d = a[0] + sign * b[0], d_abs = fabs(d), c_abs = fabs(c[0]);

    if (d_abs <= eq->smin) {
      d = d_abs = eq->smin;
      eq->info = 1;
    }
    if (c_abs > ONE && c_abs > eq->limit * d_abs) scale_all(eq, ONE / c_abs);
    c[0] /= d;
  } else if (columns == 1) {
    w = sign * b[0];
    t[0][0] = a[0] + w;
    t[0][1] = a12;
    t[0][2] = c[0];
    t[1][0] = a21;
    t[1][1] = a[1 + eq->lda] + w;
    t[1][2] = c[1];
    if (!eliminate(2, t, size, limit, x)) {
      v[0] = c[0];
      v[1] = c[1];
      w = -w;
      LALN2(eq->transa ? &yes : &no, &two, &one_column, &eq->smin, &one, a, &eq->lda, &one, &one, v, &two, &w, &zero,
	    x, &two, &factor, &norm, &info);
      scale_solution(eq, factor, 2, x);
    }
    c[0] = x[0];
    c[1] = x[1];
  } else if (rows == 1) {
    t[0][0] = a[0] + sign * b[0];
    t[0][1] = b21;
    t[0][2] = c[0];
    t[1][0] = b12;
    t[1][1] = a[0] + sign * b[1 + eq->ldb];
    t[1][2] = c[ldc];
    if (!eliminate(2, t, size, limit, x)) {
      v[0] = sign * c[0];
      v[1] = sign * c[ldc];
      w = -sign * a[0];
      LALN2(eq->transb ? &no : &yes, &two, &one_column, &eq->smin, &one, b, &eq->ldb, &one, &one, v, &two, &w, &zero,
	    x, &two, &factor, &norm, &info);
      scale_solution(eq, factor, 2, x);
    }
    c[0] = x[0];
    c[ldc] = x[1];
  } else {
    t[0][0] = a[0] + sign * b[0];
    t[0][1] = t[2][3] = a12;
    t[0][2] = t[1][3] = b21;
    t[0][3] = t[1][2] = t[2][1] = t[3][0] = ZERO;
    t[1][0] = t[3][2] = a21;
    t[1][1] = a[1 + eq->lda] + sign * b[0];
    t[2][0] = t[3][1] = b12;
    t[2][2] = a[0] + sign * b[1 + eq->ldb];
    t[3][3] = a[1 + eq->lda] + sign * b[1 + eq->ldb];
    t[0][4] = c[0];
    t[1][4] = c[1];
    t[2][4] = c[ldc];
    t[3][4] = c[ldc + 1];
    if (!eliminate(4, t, size, limit, x)) {
      v[0] = c[0];
      v[1] = c[1];
      v[2] = c[ldc];
      v[3] = c[ldc + 1];
      LASY2(eq->transa ? &yes : &no, eq->transb ? &yes : &no, &eq->isgn, &n1, &n2, a, &eq->lda, b, &eq->ldb, v, &two,
	    &factor, x, &two, &norm, &info);
      scale_solution(eq, factor, 4, x);
    }
    c[0] = x[0];
    c[1] = x[1];
    c[ldc] = x[2];
    c[ldc + 1] = x[3];
  }
  if (info != 0) eq->info = 1;
}

/* y(0:n-1) -= x * a(0:n-1) */
static inline void subtract_column(BLASLONG n, const FLOAT *a, const FLOAT *x, FLOAT *y) {
  const FLOAT x0 = x[0];
  BLASLONG i;
  for (i = 0; i < n; i++) y[i] -= x0 * a[i];
}

/* x -= a(0:n-1)**T * y(0:n-1) */
static inline void subtract_product(BLASLONG n, const FLOAT *a, const FLOAT *y, FLOAT *x) {
  FLOAT sum = ZERO;
  BLASLONG i;
  for (i = 0; i < n; i++) sum += a[i] * y[i];
  x[0] -= sum;
}

#else

#define IS_PAIR(x, i) 0

/* Calculates element (k, l) of X */
static void diagonal_block(equation *eq, BLASLONG k, int rows, BLASLONG l, int columns) {
  const FLOAT *a = A(k, k), *b = B(l, l);
  FLOAT *c = C(k, l), re, im, size, c_size, c_re, c_im;

  re = a[0] + eq->isgn * b[0];
  im = (eq->transa ? -a[1] : a[1]) + eq->isgn * (eq->transb ? -b[1] : b[1]);
  size = fabs(re) + fabs(im);
  if (size <= eq->smin) {
    re = size = eq->smin;
    im = ZERO;
    eq->info = 1;
  }
  c_size = fabs(c[0]) + fabs(c[1]);
  if (c_size > ONE && c_size > eq->limit * size) scale_all(eq, ONE / c_size);
  c_re = c[0];
  c_im = c[1];
  if (size < LARGE && size > ONE / LARGE && c_size < LARGE && (c_size > ONE / LARGE || c_size == ZERO)) {
    const FLOAT inverse = ONE / (re * re + im * im);
    c[0] = (c_re * re + c_im * im) * inverse;
    c[1] = (c_im * re - c_re * im) * inverse;
  } else {
    LADIV(&c_re, &c_im, &re, &im, c, c + 1);
  }
}

static inline void subtract_column(BLASLONG n, const FLOAT *a, const FLOAT *x, FLOAT *y) {
  const FLOAT re = x[0], im = x[1];
  BLASLONG i;
  for (i = 0; i < 2 * n; i += 2) {
    y[i]     -= re * a[i] - im * a[i + 1];
    y[i + 1] -= re * a[i + 1] + im * a[i];
  }
}

static inline void subtract_product(BLASLONG n, const FLOAT *a, const FLOAT *y, FLOAT *x) {
  FLOAT re = ZERO, im = ZERO;
  BLASLONG i;
  for (i = 0; i < 2 * n; i += 2) {
    re += a[i] * y[i] + a[i + 1] * y[i + 1];
    im += a[i] * y[i + 1] - a[i + 1] * y[i];
  }
  x[0] -= re;
  x[1] -= im;
}

#endif

/* Calculates X(i0:i0+m-1,j0:j0+n-1) for m, n <= NB, column by column of op(B) */
static void solve_small(equation *eq, BLASLONG i0, BLASLONG m, BLASLONG j0, BLASLONG n) {
  FLOAT x[2 * NB], one[2] = { ONE, ZERO };
  blasint m_ = m, known, inc = 1;
  BLASLONG j, k, l, done;
  int rows, columns, p, q;

  for (known = 0; known < n; known += columns) {
    if (eq->transb) {
      l = j0 + n - known - 1;
      columns = l > j0 && IS_PAIR(B, l - 1) ? 2 : 1;
      l -= columns - 1;
    } else {
      l = j0 + known;
      columns = l + 1 < j0 + n && IS_PAIR(B, l) ? 2 : 1;
    }

    if (known > 0) {
      for (q = 0; q < columns; q++) {
	for (j = 0; j < known; j++) {
	  const FLOAT *b = eq->transb ? B(l + q, l + columns + j) : B(j0 + j, l + q);
	  x[j * COMPSIZE] = -eq->isgn * b[0];
#ifdef COMPLEX
	  x[j * COMPSIZE + 1] = (eq->transb ? eq->isgn : -eq->isgn) * b[1];
#endif
	}
	GEMV("N", &m_, &known, one, C(i0, eq->transb ? l + columns : j0), &eq->ldc, x, &inc, one, C(i0, l + q), &inc);
      }
    }

    for (done = 0; done < m; done += rows) {
      if (eq->transa) {
	k = i0 + done;
	rows = done + 1 < m && IS_PAIR(A, k) ? 2 : 1;
	for (q = 0; q < columns; q++)
	  for (p = 0; p < rows; p++) subtract_product(done, A(i0, k + p), C(i0, l + q), C(k + p, l + q));
	diagonal_block(eq, k, rows, l, columns);
      } else {
	k = i0 + m - done - 1;
	rows = k > i0 && IS_PAIR(A, k - 1) ? 2 : 1;
	k -= rows - 1;
	diagonal_block(eq, k, rows, l, columns);
	for (q = 0; q < columns; q++)
	  for (p = 0; p < rows; p++) subtract_column(k - i0, A(i0, k + p), C(k + p, l + q), C(i0, l + q));
      }
    }
  }
}

/* Calculates X(i0:i0+m-1,j0:j0+n-1) */
static void solve(equation *eq, BLASLONG i0, BLASLONG m, BLASLONG j0, BLASLONG n) {
  FLOAT one[2] = { ONE, ZERO }, minus_one[2] = { -ONE, ZERO }, minus_sign[2] = { -eq->isgn, ZERO };
  blasint first, second, m_ = m, n_ = n;
  BLASLONG middle;

  if (m <= NB && n <= NB) {
    solve_small(eq, i0, m, j0, n);
  } else if (m >= n) {
    first = m / 2;
    if (IS_PAIR(A, i0 + first - 1)) first++;
    second = m - first;
    middle = i0 + first;
    if (eq->transa) {
      solve(eq, i0, first, j0, n);
      GEMM(CTRANS, "N", &second, &n_, &first, minus_one, A(i0, middle), &eq->lda, C(i0, j0), &eq->ldc, one,
	   C(middle, j0), &eq->ldc);
      solve(eq, middle, second, j0, n);
    } else {
      solve(eq, middle, second, j0, n);
      GEMM("N", "N", &first, &n_, &second, minus_one, A(i0, middle), &eq->lda, C(middle, j0), &eq->ldc, one,
	   C(i0, j0), &eq->ldc);
      solve(eq, i0, first, j0, n);
    }
  } else {
    first = n / 2;
    if (IS_PAIR(B, j0 + first - 1)) first++;
    second = n - first;
    middle = j0 + first;
    if (eq->transb) {
      solve(eq, i0, m, middle, second);
      GEMM("N", CTRANS, &m_, &first, &second, minus_sign, C(i0, middle), &eq->ldc, B(j0, middle), &eq->ldb, one,
	   C(i0, j0), &eq->ldc);
      solve(eq, i0, m, j0, first);
    } else {
      solve(eq, i0, m, j0, first);
      GEMM("N", "N", &m_, &second, &first, minus_sign, C(i0, j0), &eq->ldc, B(j0, middle), &eq->ldb, one,
	   C(i0, middle), &eq->ldc);
      solve(eq, i0, m, middle, second);
    }
  }
}

/* The largest absolute value in the upper (quasi-)triangle */
static FLOAT largest(BLASLONG n, const FLOAT *a, BLASLONG lda) {
  FLOAT result = ZERO;
  BLASLONG i, j;

  for (j = 0; j < n; j++) {
    const FLOAT *a_j = a + j * lda * COMPSIZE;
#ifdef COMPLEX
    for (i = 0; i <= 2 * j; i += 2) {
      if (fabs(a_j[i]) + fabs(a_j[i + 1]) > result) result = MAX(result, (FLOAT)hypot(a_j[i], a_j[i + 1]));
    }
#else
    for (i = 0; i <= MIN(j + 1, n - 1); i++) result = MAX(result, fabs(a_j[i]));
#endif
  }
  return result;
}

OPENBLAS_EXPORT
void NAME(char *TransA, char *TransB, blasint *Isgn, blasint *M, blasint *N, FLOAT *a, blasint *ldA, FLOAT *b,
	  blasint *ldB, FLOAT *c, blasint *ldC, FLOAT *Scale, blasint *Info) {
  equation eq;
  char transa = *TransA, transb = *TransB;
  FLOAT smallest, norm_a, norm_b;
  blasint info = 0;

  PRINT_DEBUG_NAME;

  TOUPPER(transa);
  TOUPPER(transb);

  if (*ldC < MAX(1, *M)) info = 11;
  if (*ldB < MAX(1, *N)) info = 9;
  if (*ldA < MAX(1, *M)) info = 7;
  if (*N < 0) info = 5;
  if (*M < 0) info = 4;
  if (*Isgn != 1 && *Isgn != -1) info = 3;
#ifdef COMPLEX
  if (transb != 'N' && transb != 'C') info = 2;
  if (transa != 'N' && transa != 'C') info = 1;
#else
  if (transb != 'N' && transb != 'T' && transb != 'C') info = 2;
  if (transa != 'N' && transa != 'T' && transa != 'C') info = 1;
#endif
  if (info) {
    BLASFUNC(xerbla)(ERROR_NAME, &info, sizeof(ERROR_NAME) - 1);
    *Info = -info;
    return;
  }

  *Info = 0;
  *Scale = ONE;
  if (*M == 0 || *N == 0) return;

  eq.a = a;
  eq.b = b;
  eq.c = c;
  eq.m = *M;
  eq.n = *N;
  eq.lda = *ldA;
  eq.ldb = *ldB;
  eq.ldc = *ldC;
  eq.isgn = *Isgn;
  eq.transa = transa != 'N';
  eq.transb = transb != 'N';
  eq.info = 0;
  eq.scale = ONE;

  /* The same lower limit for the sums of two eigenvalues as in the reference implementation */
  smallest = REAL_MIN * ((FLOAT)eq.m * eq.n) / REAL_EPSILON;
  norm_a = largest(eq.m, a, eq.lda);
  norm_b = largest(eq.n, b, eq.ldb);
  eq.smin = MAX(MAX(norm_a, norm_b) * REAL_EPSILON, smallest);

  /* With elements of X up to this limit, no sum of products with A and B can overflow */
  norm_a *= REAL_EPSILON;
  norm_b *= REAL_EPSILON;
  eq.limit = REAL_MAX / 8 * REAL_EPSILON / MAX(eq.m * norm_a + eq.n * norm_b, REAL_EPSILON);

  solve(&eq, 0, eq.m, 0, eq.n);

  *Scale = eq.scale;
  *Info = eq.info;
}
