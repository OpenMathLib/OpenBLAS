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

#include <float.h>
#include "openblas_utest.h"

/* Factorizes A = Q * R and compares Q * R with A, and Q**H * A with R.  The elements of A have the size
 * scale0 in columns 0, 2, ... and scale1 in the other ones.  Returns the largest difference in units
 * of the scale of its column. */
#define GEQRF_TEST(PREFIX, ORMQR, TRANS, FLOAT_T, COMPSIZE_T, EPSILON, SMALL, MEDIUM, LARGE)	\
void BLASFUNC(PREFIX ## geqrf)(blasint *, blasint *, FLOAT_T *, blasint *, FLOAT_T *,		\
	FLOAT_T *, blasint *, blasint *);							\
void BLASFUNC(ORMQR)(char *, char *, blasint *, blasint *, blasint *, FLOAT_T *, blasint *,	\
	FLOAT_T *, FLOAT_T *, blasint *, FLOAT_T *, blasint *, blasint *);			\
static double PREFIX ## geqrf_difference(blasint m, blasint n, double scale0, double scale1,	\
	int least_work)										\
{												\
	const int cs = COMPSIZE_T;								\
	blasint lda = m + 3, k = m < n ? m : n, lwork = -1, size = 96 * n, info = 0;		\
	FLOAT_T *a = malloc(sizeof(FLOAT_T) * lda * n * cs);					\
	FLOAT_T *b = malloc(sizeof(FLOAT_T) * lda * n * cs);					\
	FLOAT_T *r = malloc(sizeof(FLOAT_T) * lda * n * cs);					\
	FLOAT_T *c = malloc(sizeof(FLOAT_T) * lda * n * cs);					\
	FLOAT_T *tau = malloc(sizeof(FLOAT_T) * k * cs);					\
	FLOAT_T *work = malloc(sizeof(FLOAT_T) * size * cs);					\
	double scale[2] = { scale0, scale1 }, difference = 0.;					\
	blasint i, j;										\
												\
	for (i = 0; i < lda * n * cs; i++)							\
		a[i] = b[i] = ((double)rand() / RAND_MAX - 0.5) * scale[i / (lda * cs) & 1];	\
	for (i = 0; i < size * cs; i++) work[i] = 3.;						\
	BLASFUNC(PREFIX ## geqrf)(&m, &n, a, &lda, tau, work, &lwork, &info);			\
	lwork = least_work ? n : (blasint)work[0];						\
	if (info != 0 || lwork < n || lwork > size) difference = 1e30;				\
	else BLASFUNC(PREFIX ## geqrf)(&m, &n, a, &lda, tau, work, &lwork, &info);		\
	if (info != 0) difference = 1e30;							\
	for (i = lwork * cs; i < size * cs; i++)						\
		if (work[i] != 3.) difference = 1e30;						\
												\
	for (j = 0; j < n; j++)									\
		for (i = 0; i < lda * cs; i++)							\
			r[i + j * lda * cs] = c[i + j * lda * cs] =				\
				i / cs <= j && i / cs < m ? a[i + j * lda * cs] : 0.;		\
	BLASFUNC(ORMQR)("L", "N", &m, &n, &k, a, &lda, tau, c, &lda, work, &size, &info);	\
	for (j = 0; j < n; j++)									\
		for (i = 0; i < m * cs; i++) {							\
			double x = fabs((double)c[i + j * lda * cs] - b[i + j * lda * cs]);	\
			x /= scale[j & 1];							\
			if (isnan(x)) x = 1e30;							\
			if (x > difference) difference = x;					\
		}										\
	BLASFUNC(ORMQR)("L", TRANS, &m, &n, &k, a, &lda, tau, b, &lda, work, &size, &info);	\
	for (j = 0; j < n; j++)									\
		for (i = 0; i < m * cs; i++) {							\
			double x = fabs((double)b[i + j * lda * cs] - r[i + j * lda * cs]);	\
			x /= scale[j & 1];							\
			if (isnan(x)) x = 1e30;							\
			if (x > difference) difference = x;					\
		}										\
	free(a); free(b); free(r); free(c); free(tau); free(work);				\
	return difference;									\
}												\
CTEST(geqrf, PREFIX ## geqrf_sizes)								\
{												\
	static const blasint sizes[][2] = { {1, 1}, {5, 3}, {4, 9}, {17, 17}, {40, 40},		\
		{100, 97}, {150, 200}, {300, 260}, {1050, 1010} };				\
	int i;											\
	for (i = 0; i < (int)(sizeof(sizes) / sizeof(sizes[0])); i++) {				\
		double tolerance = 100. * (sizes[i][0] + 10) * EPSILON;				\
		ASSERT_DBL_NEAR_TOL(0., PREFIX ## geqrf_difference(sizes[i][0], sizes[i][1], 1., 1., 0), tolerance); \
		ASSERT_DBL_NEAR_TOL(0., PREFIX ## geqrf_difference(sizes[i][0], sizes[i][1], 1., 1., 1), tolerance); \
	}											\
}												\
/* Several threads divide the rows of a matrix with a few thousand rows.  The squares of the	\
 * elements of the scaled matrices are too small or too large for the data type, or only the	\
 * products of two columns are too large. */							\
CTEST(geqrf, PREFIX ## geqrf_tall)								\
{												\
	const double tolerance = 1e5 * EPSILON;							\
	ASSERT_DBL_NEAR_TOL(0., PREFIX ## geqrf_difference(10007, 5, 1., 1., 0), tolerance);	\
	ASSERT_DBL_NEAR_TOL(0., PREFIX ## geqrf_difference(9001, 70, 1., 1., 0), tolerance);	\
	ASSERT_DBL_NEAR_TOL(0., PREFIX ## geqrf_difference(9001, 20, SMALL, SMALL, 0), tolerance); \
	ASSERT_DBL_NEAR_TOL(0., PREFIX ## geqrf_difference(9001, 20, LARGE, LARGE, 0), tolerance); \
	ASSERT_DBL_NEAR_TOL(0., PREFIX ## geqrf_difference(9001, 20, MEDIUM, LARGE, 0), tolerance); \
}

#ifdef BUILD_SINGLE
GEQRF_TEST(s, sormqr, "T", float, 1, FLT_EPSILON, 1e-25, 1e16, 1e25)
#endif
#ifdef BUILD_DOUBLE
GEQRF_TEST(d, dormqr, "T", double, 1, DBL_EPSILON, 1e-250, 1e150, 1e250)
#endif
#ifdef BUILD_COMPLEX
GEQRF_TEST(c, cunmqr, "C", float, 2, FLT_EPSILON, 1e-25, 1e16, 1e25)
#endif
#ifdef BUILD_COMPLEX16
GEQRF_TEST(z, zunmqr, "C", double, 2, DBL_EPSILON, 1e-250, 1e150, 1e250)
#endif
