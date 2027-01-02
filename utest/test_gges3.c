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

/* Calculates A = Q * S * Z**H and B = Q * T * Z**H and returns the largest difference. With more than 75
 * rows, xGGES3 uses the multishift method with aggressive early deflation (xLAQZ0). */
#define GGES3_TEST(PREFIX, FLOAT_T, COMPSIZE_T, EIGENVALUES, REAL_WORK, ARG_EIGENVALUES, ARG_REAL_WORK)	\
void BLASFUNC(PREFIX ## gges3)(char *, char *, char *, blasint (*)(void), blasint *, FLOAT_T *,	\
	blasint *, FLOAT_T *, blasint *, blasint *, EIGENVALUES, FLOAT_T *, FLOAT_T *, blasint *,	\
	FLOAT_T *, blasint *, FLOAT_T *, blasint *, REAL_WORK blasint *, blasint *);			\
static double PREFIX ## gges3_difference(blasint n)							\
{													\
	blasint size = n * n * COMPSIZE_T, lwork = -1, sdim, info, i;					\
	FLOAT_T one[2] = { 1., 0. }, minus_one[2] = { -1., 0. }, zero[2] = { 0., 0. }, query[2];	\
	FLOAT_T *a = malloc(sizeof(FLOAT_T) * size), *s = malloc(sizeof(FLOAT_T) * size);		\
	FLOAT_T *b = malloc(sizeof(FLOAT_T) * size), *t = malloc(sizeof(FLOAT_T) * size);		\
	FLOAT_T *q = malloc(sizeof(FLOAT_T) * size), *z = malloc(sizeof(FLOAT_T) * size);		\
	FLOAT_T *c = malloc(sizeof(FLOAT_T) * size), *rwork = malloc(sizeof(FLOAT_T) * 8 * n);		\
	FLOAT_T *alpha = malloc(sizeof(FLOAT_T) * 2 * n), *beta = malloc(sizeof(FLOAT_T) * 2 * n);	\
	FLOAT_T *work;											\
	double difference = 0.;										\
													\
	for (i = 0; i < size; i++) {									\
		a[i] = s[i] = (double)rand() / RAND_MAX - 0.5;						\
		b[i] = t[i] = (double)rand() / RAND_MAX - 0.5;						\
	}												\
	BLASFUNC(PREFIX ## gges3)("V", "V", "N", NULL, &n, s, &n, t, &n, &sdim, ARG_EIGENVALUES, beta,	\
		q, &n, z, &n, query, &lwork, ARG_REAL_WORK NULL, &info);				\
	lwork = (blasint)query[0];									\
	work = malloc(sizeof(FLOAT_T) * lwork * COMPSIZE_T);						\
	BLASFUNC(PREFIX ## gges3)("V", "V", "N", NULL, &n, s, &n, t, &n, &sdim, ARG_EIGENVALUES, beta,	\
		q, &n, z, &n, work, &lwork, ARG_REAL_WORK NULL, &info);					\
	ASSERT_EQUAL(0, info);										\
	BLASFUNC(PREFIX ## gemm)("N", "N", &n, &n, &n, one, q, &n, s, &n, zero, c, &n);			\
	BLASFUNC(PREFIX ## gemm)("N", "C", &n, &n, &n, one, c, &n, z, &n, minus_one, a, &n);		\
	BLASFUNC(PREFIX ## gemm)("N", "N", &n, &n, &n, one, q, &n, t, &n, zero, c, &n);			\
	BLASFUNC(PREFIX ## gemm)("N", "C", &n, &n, &n, one, c, &n, z, &n, minus_one, b, &n);		\
	for (i = 0; i < size; i++) {									\
		difference = fmax(difference, fabs(a[i]));						\
		difference = fmax(difference, fabs(b[i]));						\
	}												\
	free(a); free(b); free(s); free(t); free(q); free(z); free(c);					\
	free(rwork); free(alpha); free(beta); free(work);						\
	return difference;										\
}													\
													\
CTEST(gges3, PREFIX ## gges3_reconstruction)								\
{													\
	ASSERT_DBL_NEAR_TOL(0., PREFIX ## gges3_difference(80), sizeof(FLOAT_T) == 4 ? 1e-4 : 1e-12);	\
}

/* For real matrices, alpha holds the real and then the imaginary parts of the numerators. */
#define COMMA ,
#ifdef BUILD_SINGLE
GGES3_TEST(s, float, 1, float * COMMA float *, , alpha COMMA alpha + n, )
#endif
#ifdef BUILD_DOUBLE
GGES3_TEST(d, double, 1, double * COMMA double *, , alpha COMMA alpha + n, )
#endif
#ifdef BUILD_COMPLEX
GGES3_TEST(c, float, 2, float *, float * COMMA, alpha, rwork COMMA)
#endif
#ifdef BUILD_COMPLEX16
GGES3_TEST(z, double, 2, double *, double * COMMA, alpha, rwork COMMA)
#endif
