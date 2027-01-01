/*****************************************************************************
Copyright (c) 2027, The OpenBLAS Project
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

#include <float.h>
#include "openblas_utest.h"

/* Solves op(A) * X + isgn * X * op(B) = scale * C and compares both sides.  The error of each element is relative to
 * the sum of the absolute values of all its products.  The matrices are made in double precision, with cs numbers
 * for each element, and converted in the functions below. */

typedef void (*trsyl_solver)(char *, char *, blasint *, blasint *, blasint *, double *, blasint *, double *, blasint *,
			     double *, blasint *, double *, blasint *);

/* NORMAL: no sum of two eigenvalues is small, and all elements are multiplied by factor
 * GROWTH: the elements of X grow with factor from each row or column to the next
 * SINGULAR: A and -isgn * B have the same eigenvalues
 * TINY: the same as NORMAL, but the first of three or more diagonal elements is much larger than all others */
enum { NORMAL, GROWTH, SINGULAR, TINY };

static double random_number(void) {
	return 2. * rand() / RAND_MAX - 1.;
}

/* Makes the upper triangle A (for isgn = 0) or B, for real numbers with some 2 x 2 blocks on the diagonal */
static void triangle(double *a, blasint n, blasint ld, int cs, int kind, blasint isgn, double factor, double unused) {
	const double sign = isgn == 0 ? 1. : kind == SINGULAR ? -isgn : isgn;
	const double scale = kind == GROWTH ? sign : sign * factor;
	const double width = isgn != 0 && kind != SINGULAR ? 3. : 1.;
	blasint i, j;

	for (i = 0; i < ld * n * cs; i++) a[i] = unused;
	for (j = 0; j < n; j++) {
		double *a_j = a + j * ld * cs;
		for (i = 0; i < j * cs; i++)
			a_j[i] = kind != GROWTH ? scale * random_number() : i / cs == j - 1 ? -sign * factor : 0.;
		a_j[j * cs] = scale * (kind == NORMAL ? 2. + random_number() : 0.5);
		if (cs == 2) a_j[j * cs + 1] = kind == SINGULAR ? 0. : scale * random_number();
		else if (j + 1 < n) a_j[j + 1] = 0.;
	}
	if (cs == 1) {
		for (j = n > 2; j + 1 < n; j += j % 2 ? 3 : 2) {
			if (kind == NORMAL && j % 4 == 1) a[j + j * ld] *= 1e-3;
			a[j + 1 + (j + 1) * ld] = a[j + j * ld];
			a[j + (j + 1) * ld] = 0.7 * width * scale;
			a[j + 1 + j * ld] = -0.4 * width * scale;
		}
	}
	if (kind == TINY && n > 2) a[0] = 2. * sign;
}

/* Adds factor * op(A)(row,column) * x to sum and the absolute value to size */
static void add_product(const double *a, blasint ld, int cs, int trans, blasint row, blasint column, double factor,
			const double *x, double *sum, double *size) {
	const blasint i = trans ? column : row, j = trans ? row : column;
	const double *a_ij = a + (i + j * ld) * cs;
	double re, im, x_im;

	if (i > j + (cs == 1)) return;
	re = factor * a_ij[0];
	im = cs == 1 ? 0. : trans ? -factor * a_ij[1] : factor * a_ij[1];
	x_im = cs == 1 ? 0. : x[1];
	sum[0] += re * x[0] - im * x_im;
	sum[1] += re * x_im + im * x[0];
	*size += (fabs(re) + fabs(im)) * (fabs(x[0]) + fabs(x_im));
}

static double trsyl_error(trsyl_solver solve, int cs, blasint m, blasint n, int transa, int transb, blasint isgn,
			  int kind, double factor, double *scale, blasint *info) {
	blasint lda = m + 1, ldb = n + 2, ldc = m + 3, i, j, k;
	double *a = malloc(sizeof(double) * lda * m * cs), *b = malloc(sizeof(double) * ldb * n * cs);
	double *c = malloc(sizeof(double) * ldc * n * cs), *x = malloc(sizeof(double) * ldc * n * cs);
	double error = 0.;

	/* Nothing may be read from the other triangle and below row m or n */
	triangle(a, m, lda, cs, kind, 0, factor, transa ? NAN : 1e30);
	triangle(b, n, ldb, cs, kind, isgn, factor, transb ? NAN : 1e30);
	for (i = 0; i < ldc * n * cs; i++) x[i] = c[i] = i % (ldc * cs) < m * cs ? random_number() : 7.;

	solve(transa ? (cs == 1 ? "T" : "C") : "N", transb ? "c" : "n", &isgn, &m, &n, a, &lda, b, &ldb, x, &ldc, scale,
	      info);

	for (j = 0; j < n; j++) {
		for (i = 0; i < m; i++) {
			const double *c_ij = c + (i + j * ldc) * cs;
			double sum[2] = { -*scale * c_ij[0], cs == 2 ? -*scale * c_ij[1] : 0. };
			double size = fabs(sum[0]) + fabs(sum[1]);
			for (k = 0; k < m; k++)
				add_product(a, lda, cs, transa, i, k, 1., x + (k + j * ldc) * cs, sum, &size);
			for (k = 0; k < n; k++)
				add_product(b, ldb, cs, transb, k, j, isgn, x + (i + k * ldc) * cs, sum, &size);
			sum[0] = (fabs(sum[0]) + fabs(sum[1])) / size;
			if (sum[0] > error) error = sum[0];
			if (isnan(sum[0]) || isinf(sum[0])) error = 1e30;
		}
	}
	for (i = 0; i < ldc * n * cs; i++)
		if (i % (ldc * cs) >= m * cs && x[i] != 7.) error = 1e30;
	free(a); free(b); free(c); free(x);
	return error;
}

/* A solver with double precision arguments for each type, and the tests */
#define TRSYL_TEST(TRSYL, FLOAT_T, COMPSIZE_T, EPSILON, SMALL, RATE, RATE_VECTOR)		\
void BLASFUNC(TRSYL)(char *, char *, blasint *, blasint *, blasint *, FLOAT_T *, blasint *,	\
	FLOAT_T *, blasint *, FLOAT_T *, blasint *, FLOAT_T *, blasint *);			\
static void TRSYL ## _solve(char *transa, char *transb, blasint *isgn, blasint *m, blasint *n,	\
	double *a, blasint *lda, double *b, blasint *ldb, double *c, blasint *ldc,		\
	double *scale, blasint *info)								\
{												\
	blasint sizes[3], i;									\
	FLOAT_T *copy, *a_, *b_, *c_, scale_;							\
	sizes[0] = *lda * *m * COMPSIZE_T;							\
	sizes[1] = *ldb * *n * COMPSIZE_T;							\
	sizes[2] = *ldc * *n * COMPSIZE_T;							\
	copy = malloc(sizeof(FLOAT_T) * (sizes[0] + sizes[1] + sizes[2]));			\
	a_ = copy;										\
	b_ = a_ + sizes[0];									\
	c_ = b_ + sizes[1];									\
	for (i = 0; i < sizes[0]; i++) a[i] = a_[i] = a[i];					\
	for (i = 0; i < sizes[1]; i++) b[i] = b_[i] = b[i];					\
	for (i = 0; i < sizes[2]; i++) c_[i] = c[i];						\
	BLASFUNC(TRSYL)(transa, transb, isgn, m, n, a_, lda, b_, ldb, c_, ldc, &scale_, info);	\
	for (i = 0; i < sizes[2]; i++) c[i] = c_[i];						\
	*scale = scale_;									\
	free(copy);										\
}												\
static void TRSYL ## _check(blasint m, blasint n, int kind, double factor)			\
{												\
	double scale, error;									\
	blasint info;										\
	int k;											\
	for (k = 0; k < 8; k++) {								\
		error = trsyl_error(TRSYL ## _solve, COMPSIZE_T, m, n, k & 1, k & 2, k & 4 ? 1 : -1, \
			kind, factor, &scale, &info);						\
		/* For TINY, an equation with much larger eigenvalues is solved instead */	\
		ASSERT_DBL_NEAR_TOL(0., error, kind == TINY ? 2. : 50. * EPSILON);		\
		ASSERT_EQUAL(kind == SINGULAR || kind == TINY, info);				\
		if (kind == NORMAL) ASSERT_TRUE(scale == 1.);					\
		if (kind == GROWTH) ASSERT_TRUE(scale < 1. && scale > 0.);			\
	}											\
}												\
CTEST(trsyl, TRSYL)										\
{												\
	static const blasint sizes[][2] = { {1, 1}, {2, 2}, {1, 7}, {9, 1}, {5, 4}, {24, 24},	\
		{25, 23}, {70, 2}, {3, 110}, {65, 60}, {50, 101} };				\
	int i;											\
	for (i = 0; i < (int)(sizeof(sizes) / sizeof(sizes[0])); i++)				\
		TRSYL ## _check(sizes[i][0], sizes[i][1], NORMAL, 1.);				\
	TRSYL ## _check(10, 10, NORMAL, SMALL);							\
	TRSYL ## _check(10, 10, NORMAL, 0.01 / SMALL);						\
}												\
CTEST(trsyl, TRSYL ## _scale)									\
{												\
	int i;											\
	for (i = 0; i < 8; i++) {								\
		TRSYL ## _check(40, 41, GROWTH, RATE * (1. + i / 8.));				\
		TRSYL ## _check(50, 1, GROWTH, RATE_VECTOR * (1. + i / 8.));			\
		TRSYL ## _check(1, 50, GROWTH, RATE_VECTOR * (1. + i / 8.));			\
	}											\
}												\
CTEST(trsyl, TRSYL ## _singular)								\
{												\
	TRSYL ## _check(1, 1, SINGULAR, 1.);							\
	TRSYL ## _check(2, 2, SINGULAR, 1.);							\
	TRSYL ## _check(5, 4, SINGULAR, 1.);							\
	TRSYL ## _check(3, 1, TINY, 1e-20);							\
	TRSYL ## _check(1, 3, TINY, 1e-20);							\
}

#ifdef BUILD_SINGLE
TRSYL_TEST(strsyl, float, 1, FLT_EPSILON, 1e-25, 10., 60.)
#endif
#ifdef BUILD_DOUBLE
TRSYL_TEST(dtrsyl, double, 1, DBL_EPSILON, 1e-200, 1e8, 2e13)
#endif
#ifdef BUILD_COMPLEX
TRSYL_TEST(ctrsyl, float, 2, FLT_EPSILON, 1e-25, 1.8, 10.)
#endif
#ifdef BUILD_COMPLEX16
TRSYL_TEST(ztrsyl, double, 2, DBL_EPSILON, 1e-200, 5e4, 1e8)
#endif
