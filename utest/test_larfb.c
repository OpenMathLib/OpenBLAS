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

#define ORDER 300	/* of the block reflector */
#define COUNT 170	/* of the columns or rows it is applied to */
#define K 32

/* Applies a block reflector to all columns (rows) of C at once, which may use several threads,
 * and to one column (row) after the other, for all variants of xLARFB.  The two results have to
 * agree for any V and T.  The parts of V and T that must not be read are set to NaN. */
#define LARFB_TEST(PREFIX, FLOAT_T, COMPSIZE_T, EPSILON)					\
void BLASFUNC(PREFIX ## larfb)(char *, char *, char *, char *, blasint *, blasint *,		\
	blasint *, FLOAT_T *, blasint *, FLOAT_T *, blasint *, FLOAT_T *, blasint *,		\
	FLOAT_T *, blasint *);									\
static double PREFIX ## larfb_difference(int right, int trans, int backward, int rowwise)	\
{												\
	const int cs = COMPSIZE_T;								\
	char *s = right ? "R" : "L", *d = backward ? "B" : "F", *v = rowwise ? "R" : "C";	\
	char *t = !trans ? "N" : cs == 2 ? "C" : "T";						\
	blasint m = right ? COUNT : ORDER, n = right ? ORDER : COUNT, k = K, one = 1;		\
	blasint m1 = right ? 1 : m, n1 = right ? n : 1, ldv = rowwise ? K : ORDER;		\
	blasint ldc = m + 1, ldw = COUNT;							\
	FLOAT_T *a = malloc(sizeof(FLOAT_T) * ORDER * K * cs);					\
	FLOAT_T *b = malloc(sizeof(FLOAT_T) * K * K * cs);					\
	FLOAT_T *c = malloc(sizeof(FLOAT_T) * ldc * n * cs);					\
	FLOAT_T *e = malloc(sizeof(FLOAT_T) * ldc * n * cs);					\
	FLOAT_T *w = malloc(sizeof(FLOAT_T) * COUNT * K * cs);					\
	double difference = 0.;									\
	int i, j, l;										\
												\
	for (i = 0; i < ORDER * K * cs; i++) a[i] = (FLOAT_T)rand() / (FLOAT_T)RAND_MAX - 0.5;	\
	for (i = 0; i < K * K * cs; i++) b[i] = ((FLOAT_T)rand() / (FLOAT_T)RAND_MAX - 0.5) / K; \
	for (i = 0; i < ldc * n * cs; i++) c[i] = e[i] = (FLOAT_T)rand() / (FLOAT_T)RAND_MAX;	\
	for (j = 0; j < K; j++) {								\
		for (i = 0; i < K; i++) {							\
			/* element i of reflector j, in the triangle of V */			\
			int row = (backward ? ORDER - K : 0) + i;				\
			for (l = 0; l < cs; l++) {						\
				if (backward ? i >= j : i <= j)					\
					a[(rowwise ? j + row * ldv : row + j * ldv) * cs + l] = NAN; \
				if (backward ? i < j : i > j) b[(i + j * K) * cs + l] = NAN;	\
			}									\
		}										\
	}											\
	BLASFUNC(PREFIX ## larfb)(s, t, d, v, &m, &n, &k, a, &ldv, b, &k, c, &ldc, w, &ldw);	\
	for (i = 0; i < COUNT; i++)								\
		BLASFUNC(PREFIX ## larfb)(s, t, d, v, &m1, &n1, &k, a, &ldv, b, &k,		\
			e + i * (right ? 1 : ldc) * cs, &ldc, w, &one);				\
	for (i = 0; i < ldc * n * cs; i++) {							\
		double x = fabs((double)c[i] - (double)e[i]);					\
		if (isnan(x)) x = 1e30;								\
		if (x > difference) difference = x;						\
	}											\
	free(a); free(b); free(c); free(e); free(w);						\
	return difference;									\
}												\
CTEST(larfb, PREFIX ## larfb_threads)								\
{												\
	int variant;										\
	for (variant = 0; variant < 16; variant++)						\
		ASSERT_DBL_NEAR_TOL(0., PREFIX ## larfb_difference(variant & 1, variant >> 1 & 1, \
			variant >> 2 & 1, variant >> 3), 1e4 * EPSILON);			\
}

#ifdef BUILD_SINGLE
LARFB_TEST(s, float, 1, FLT_EPSILON)
#endif
#ifdef BUILD_DOUBLE
LARFB_TEST(d, double, 1, DBL_EPSILON)
#endif
#ifdef BUILD_COMPLEX
LARFB_TEST(c, float, 2, FLT_EPSILON)
#endif
#ifdef BUILD_COMPLEX16
LARFB_TEST(z, double, 2, DBL_EPSILON)
#endif
