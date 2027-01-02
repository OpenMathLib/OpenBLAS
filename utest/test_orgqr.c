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

/* Compares the matrix Q of xORGQR with the one that xORMQR makes from the unit matrix.  Nothing may be read
 * from the upper triangle and from the columns behind column k, and nothing written outside of Q and WORK. */
#define ORGQR_TEST(PREFIX, ORGQR, ORMQR, FLOAT_T, COMPSIZE_T, EPSILON)				\
void BLASFUNC(PREFIX ## geqrf)(blasint *, blasint *, FLOAT_T *, blasint *, FLOAT_T *,		\
	FLOAT_T *, blasint *, blasint *);							\
void BLASFUNC(ORGQR)(blasint *, blasint *, blasint *, FLOAT_T *, blasint *, FLOAT_T *,		\
	FLOAT_T *, blasint *, blasint *);							\
void BLASFUNC(ORMQR)(char *, char *, blasint *, blasint *, blasint *, FLOAT_T *, blasint *,	\
	FLOAT_T *, FLOAT_T *, blasint *, FLOAT_T *, blasint *, blasint *);			\
static double ORGQR ## _difference(blasint m, blasint n, blasint k, int least_work)		\
{												\
	const int cs = COMPSIZE_T;								\
	blasint lda = m + 3, lwork = -1, size = 96 * n, info = 0;				\
	FLOAT_T *a = malloc(sizeof(FLOAT_T) * lda * n * cs);					\
	FLOAT_T *q = malloc(sizeof(FLOAT_T) * lda * n * cs);					\
	FLOAT_T *tau = malloc(sizeof(FLOAT_T) * n * cs);					\
	FLOAT_T *work = malloc(sizeof(FLOAT_T) * size * cs);					\
	double difference = 0.;									\
	blasint i, j;										\
												\
	for (i = 0; i < lda * n * cs; i++) a[i] = (double)rand() / RAND_MAX - 0.5;		\
	BLASFUNC(PREFIX ## geqrf)(&m, &n, a, &lda, tau, work, &size, &info);			\
	for (j = 0; j < n; j++)									\
		for (i = 0; i < lda * cs; i++)							\
			q[i + j * lda * cs] = i == j * cs;					\
	BLASFUNC(ORMQR)("L", "N", &m, &n, &k, a, &lda, tau, q, &lda, work, &size, &info);	\
	for (j = 0; j < n; j++) {								\
		for (i = 0; i < lda * cs; i++)							\
			if (i / cs <= j || j >= k || i / cs >= m) a[i + j * lda * cs] = NAN;	\
		if (j >= k) tau[j * cs] = NAN;							\
	}											\
												\
	BLASFUNC(ORGQR)(&m, &n, &k, a, &lda, tau, work, &lwork, &info);				\
	lwork = least_work ? n : (blasint)work[0];						\
	if (info != 0 || lwork < n || lwork > size) difference = 1e30;				\
	for (i = 0; i < size * cs; i++) work[i] = 3.;						\
	if (difference == 0.) BLASFUNC(ORGQR)(&m, &n, &k, a, &lda, tau, work, &lwork, &info);	\
	if (info != 0) difference = 1e30;							\
	for (i = lwork * cs; i < size * cs; i++)						\
		if (work[i] != 3.) difference = 1e30;						\
	for (j = 0; j < n; j++)									\
		for (i = 0; i < lda * cs; i++) {						\
			double x = fabs((double)a[i + j * lda * cs] - q[i + j * lda * cs]);	\
			if (i / cs >= m) x = isnan(a[i + j * lda * cs]) ? 0. : 1e30;		\
			else if (isnan(x)) x = 1e30;						\
			if (x > difference) difference = x;					\
		}										\
	free(a); free(q); free(tau); free(work);						\
	return difference;									\
}												\
CTEST(orgqr, ORGQR)										\
{												\
	static const blasint sizes[][3] = { {1, 1, 1}, {1, 1, 0}, {5, 3, 3}, {9, 5, 2}, {30, 20, 0},\
		{30, 20, 1}, {33, 33, 33}, {70, 64, 50}, {150, 130, 129}, {4100, 20, 20} };	\
	int i;											\
	for (i = 0; i < (int)(sizeof(sizes) / sizeof(sizes[0])); i++) {				\
		const blasint *s = sizes[i];							\
		ASSERT_DBL_NEAR_TOL(0., ORGQR ## _difference(s[0], s[1], s[2], 0), 100. * EPSILON); \
		ASSERT_DBL_NEAR_TOL(0., ORGQR ## _difference(s[0], s[1], s[2], 1), 100. * EPSILON); \
	}											\
}

#ifdef BUILD_SINGLE
ORGQR_TEST(s, sorgqr, sormqr, float, 1, FLT_EPSILON)
#endif
#ifdef BUILD_DOUBLE
ORGQR_TEST(d, dorgqr, dormqr, double, 1, DBL_EPSILON)
#endif
#ifdef BUILD_COMPLEX
ORGQR_TEST(c, cungqr, cunmqr, float, 2, FLT_EPSILON)
#endif
#ifdef BUILD_COMPLEX16
ORGQR_TEST(z, zungqr, zunmqr, double, 2, DBL_EPSILON)
#endif
