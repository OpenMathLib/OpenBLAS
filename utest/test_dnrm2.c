/*****************************************************************************
Copyright (c) 2011-2022, The OpenBLAS Project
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
#include <math.h>
#include "openblas_utest.h"

/* In the RVV scaled sum the first chunk can contain only zeros and
 * NaNs. A later nonzero must not hide a NaN from that chunk. */
#if defined(NAN) && (defined(CORE_RISCV64_ZVL128B) || defined(CORE_RISCV64_ZVL256B) || defined(CORE_X280))
#ifdef BUILD_DOUBLE
CTEST(dnrm2, nan_at_zero_scale)
{
	blasint n = 2, inc = 1;
	double x[513] = {0.0};
	x[0] = NAN;
	ASSERT_TRUE(isnan(BLASFUNC(dnrm2)(&n, x, &inc)));
	n = 257;
	inc = 2;
	x[512] = 3.0;
	ASSERT_TRUE(isnan(BLASFUNC(dnrm2)(&n, x, &inc)));
	x[0] = 0.0;
	x[512] = NAN;
	ASSERT_TRUE(isnan(BLASFUNC(dnrm2)(&n, x, &inc)));
}
#endif
#ifdef BUILD_SINGLE
CTEST(snrm2, nan_at_zero_scale)
{
	blasint n = 2, inc = 1;
	float x[513] = {0.0f};
	x[0] = NAN;
	ASSERT_TRUE(isnan(BLASFUNC(snrm2)(&n, x, &inc)));
	n = 257;
	inc = 2;
	x[512] = 3.0f;
	ASSERT_TRUE(isnan(BLASFUNC(snrm2)(&n, x, &inc)));
	x[0] = 0.0f;
	x[512] = NAN;
	ASSERT_TRUE(isnan(BLASFUNC(snrm2)(&n, x, &inc)));
}
#endif

/* The complex kernels: a NaN must not get lost at zero scale, and an
 * infinite element gives +Inf unless there is a NaN as well. */
#define COMPLEX_NRM2_NAN_INF(NRM2, TYPE)                                      \
	do {                                                                  \
		blasint n, inc, i;                                            \
		TYPE x[4 * 70];                                               \
		for (inc = 1; inc <= 2; inc++) {                              \
			for (n = 1; n <= 70; n++) {                           \
				const blasint last = 2 * inc * (n - 1);       \
				for (i = 0; i < 4 * 70; i++) x[i] = NAN;      \
				ASSERT_TRUE(isnan(NRM2(&n, x, &inc)));        \
				for (i = 0; i < 4 * 70; i++) x[i] = 0;        \
				x[0] = NAN;                                   \
				ASSERT_TRUE(isnan(NRM2(&n, x, &inc)));        \
				for (i = 0; i < 4 * 70; i++) x[i] = 1;        \
				x[last + 1] = -INFINITY;                      \
				ASSERT_TRUE(NRM2(&n, x, &inc) == INFINITY);   \
				x[0] = NAN;                                   \
				ASSERT_TRUE(isnan(NRM2(&n, x, &inc)));        \
			}                                                     \
		}                                                             \
	} while (0)

#ifdef BUILD_COMPLEX16
CTEST(dznrm2, nan_and_inf)
{
	COMPLEX_NRM2_NAN_INF(BLASFUNC(dznrm2), double);
}
#endif
#ifdef BUILD_COMPLEX
CTEST(scnrm2, nan_and_inf)
{
	COMPLEX_NRM2_NAN_INF(BLASFUNC(scnrm2), float);
}
#endif
#endif

/* #6094. These targets use the shared arm64 assembly kernels. The exact
 * norms of the pairs below lie between MAX - 0.5 ulp and MAX. */
#if (defined(CORE_ARMV8) || defined(CORE_NEOVERSEN1)) && !defined(DYNAMIC_ARCH)
#include <float.h>

#ifdef BUILD_DOUBLE
CTEST(dnrm2, finite_near_overflow)
{
	blasint n = 2, inc = 2;
	double x[] = {0x1.a681399499ad2p+1023, 0., 0x1.2131e6d880433p+1023};
	ASSERT_TRUE(BLASFUNC(dnrm2)(&n, x, &inc) == DBL_MAX);
	x[0] = x[2] = DBL_MAX;
	ASSERT_TRUE(BLASFUNC(dnrm2)(&n, x, &inc) > DBL_MAX);
}
#endif

#ifdef BUILD_COMPLEX16
CTEST(dznrm2, finite_near_overflow)
{
	blasint n = 1, inc = 1;
	double x[] = {0x1.a681399499ad2p+1023, 0x1.2131e6d880433p+1023};
	ASSERT_TRUE(BLASFUNC(dznrm2)(&n, x, &inc) == DBL_MAX);
}
#endif

#ifdef BUILD_SINGLE
CTEST(snrm2, finite_near_overflow)
{
	blasint n = 2, inc = 1;
	float x[] = {0x1.800008p+127f, 0x1.52a7eep+127f};
	ASSERT_TRUE(BLASFUNC(snrm2)(&n, x, &inc) == FLT_MAX);
}
#endif

#ifdef BUILD_COMPLEX
CTEST(scnrm2, finite_near_overflow)
{
	blasint n = 1, inc = 1;
	float x[] = {0x1.800008p+127f, 0x1.52a7eep+127f};
	ASSERT_TRUE(BLASFUNC(scnrm2)(&n, x, &inc) == FLT_MAX);
}
#endif
#endif

/* For the arm64 kernel nrm2_neon.c: the correctly rounded norm of c * a with
 * integers a whose squares add up to root^2. All c * a are exact, but most of
 * their squares are not. c * root is the norm before the rounding. It is a
 * tie for root = 5 * 2^k, and up to 1/32 ulp away from one for the others. */
#if defined(__aarch64__) && !defined(DYNAMIC_ARCH) && !defined(CORE_GENERIC) && \
    !defined(CORE_THUNDERX2T99) && !defined(CORE_THUNDERX3T110)
#define EXACT_NORMS(NAME, TYPE, COMPONENTS, C, ...)                           \
CTEST(NAME, correctly_rounded)                                                \
{                                                                             \
	static const TYPE scales[] = {1, __VA_ARGS__};                        \
	static TYPE x[10000];                                                 \
	unsigned int seed = 1;                                                \
	int i, k, root, s;                                                    \
	blasint n, inc;                                                       \
	for (root = 0; root < 96; root++)                                     \
	for (s = 0; s < (int)(sizeof(scales) / sizeof(scales[0])); s++)       \
	for (inc = -2; inc <= 3; inc++) {                                     \
		const int step = COMPONENTS * abs((int)inc);                  \
		const TYPE c = (TYPE)(C) * scales[s];                         \
		int rest = root * root;                                       \
		if (inc == 0 || (root && root % 5 == 0 && 80 % root == 0))    \
			continue;                                             \
		for (i = 0; i < 10000; i++) x[i] = NAN;                       \
		for (n = 0; rest > 0 || n < 2; n++)                           \
			for (k = 0; k < COMPONENTS; k++) {                    \
				int a;                                        \
				seed = seed * 1103515245u + 12345u;           \
				/* growing numbers for odd roots */           \
				a = (seed >> 16) % 5;                         \
				if (root % 2) a <<= n < 20 ? n / 4 : 5;       \
				while (a * a > rest) a /= 2;                  \
				rest -= a * a;                                \
				x[n * step + k] = seed >> 30 & 1 ? -a * c : a * c; \
			}                                                     \
		ASSERT_TRUE(BLASFUNC(NAME)(&n, x, &inc) == root * c);         \
		x[(n - 1) * step + COMPONENTS - 1] = -INFINITY;               \
		ASSERT_TRUE(BLASFUNC(NAME)(&n, x, &inc) == INFINITY);         \
		x[0] = NAN;                                                   \
		ASSERT_TRUE(isnan(BLASFUNC(NAME)(&n, x, &inc)));              \
	}                                                                     \
}
#ifdef BUILD_DOUBLE
EXACT_NORMS(dnrm2, double, 1, 0x1.5555555555552p+0, 0x1p-1000, 0x1p-530, 0x1p+1000)
#endif
#ifdef BUILD_COMPLEX16
EXACT_NORMS(dznrm2, double, 2, 0x1.5555555555552p+0, 0x1p-1000, 0x1p-530, 0x1p+1000)
#endif
#ifdef BUILD_SINGLE
EXACT_NORMS(snrm2, float, 1, 0x1.555554p+0f, 0x1p-120f, 0x1p+110f)
#endif
#ifdef BUILD_COMPLEX
EXACT_NORMS(scnrm2, float, 2, 0x1.555554p+0f, 0x1p-120f, 0x1p+110f)
#endif
#endif

#if defined(BUILD_DOUBLE)

#ifndef INFINITY
#define INFINITY HUGE_VAL
#endif

CTEST(dnrm2,dnrm2_inf)
{
	int i;
	double x[29];
	blasint incx=1;
	blasint n=28;
	double res1=0.0f, res2=INFINITY;

	for (i=0;i<n;i++)x[i]=0.0f;
	x[10]=-INFINITY;
	res1=BLASFUNC(dnrm2)(&n, x, &incx);
	ASSERT_DBL_NEAR_TOL(res2, res1, DOUBLE_EPS);

}
CTEST(dnrm2,dnrm2_tiny)
{
	int i;
	double x[29];
	blasint incx=1;
	blasint n=28;
	double res1=0.0f, res2=0.0f;

	for (i=0;i<n;i++)x[i]=7.457008414e-310;
	res1=BLASFUNC(dnrm2)(&n, x, &incx);
	ASSERT_DBL_NEAR_TOL(res2, res1, DOUBLE_EPS);
}
CTEST(dnrm2,dnrm2_neg_incx)
{
	int i;
	double x[5];
	blasint incx=-1;
	blasint n=5;
	double res1, res2;

	for (i=0;i<n;i++)x[i]=10.0;
	res1=BLASFUNC(dnrm2)(&n, x, &incx);
	res2 = sqrt(500.0);
	ASSERT_DBL_NEAR_TOL(res2, res1, DOUBLE_EPS);
}

#if (defined(__x86_64__) || (defined(__i386__) && !defined(OPENBLAS_GENERIC))) && (defined(__GNUC__) || defined(__clang__))
CTEST(dnrm2,dnrm2_x87_precision_control)
{
	int i;
	blasint n = 4 + 4096;
	blasint n_pair = 2;
	blasint n_zero = 0;
	blasint incx = 1;
	blasint inc_zero = 0;
	double x[4 + 4096];
	double x_pair[2];
	unsigned short cw_orig = 0, cw_64 = 0, cw_53 = 0, cw_24 = 0, cw_after = 0;
	double res_64, res_53, res_24, res_pair;

	for (i = 0; i < 4; i++) x[i] = 1.0;
	for (i = 4; i < n; i++) x[i] = ldexp(1.0, -27);
	x_pair[0] = 1.0;
	x_pair[1] = ldexp(1.0, -15);

	__asm__ __volatile__("fnstcw %0" : "=m"(cw_orig));

	cw_64 = (unsigned short)(cw_orig | 0x0300u);
	__asm__ __volatile__("fldcw %0" : : "m"(cw_64));
	res_64 = BLASFUNC(dnrm2)(&n, x, &incx);

	/* 53-bit significand (Windows MSVC default 0x027f) must match 64-bit mode */
	cw_53 = (unsigned short)((cw_orig & ~0x0300u) | 0x0200u);
	__asm__ __volatile__("fldcw %0" : : "m"(cw_53));
	res_53 = BLASFUNC(dnrm2)(&n, x, &incx);
	__asm__ __volatile__("fnstcw %0" : "=m"(cw_after));
	__asm__ __volatile__("fldcw %0" : : "m"(cw_orig));
	ASSERT_EQUAL(cw_53, cw_after);
	ASSERT_DBL_NEAR_TOL(res_64, res_53, DOUBLE_EPS);

	/* 24-bit significand (0x007f) and early-return paths */
	cw_24 = (unsigned short)(cw_orig & ~0x0300u);
	__asm__ __volatile__("fldcw %0" : : "m"(cw_24));
	res_24 = BLASFUNC(dnrm2)(&n, x, &incx);
	__asm__ __volatile__("fnstcw %0" : "=m"(cw_after));
	ASSERT_EQUAL(cw_24, cw_after);
	ASSERT_DBL_NEAR_TOL(res_64, res_24, DOUBLE_EPS);

	res_pair = BLASFUNC(dnrm2)(&n_pair, x_pair, &incx);
	__asm__ __volatile__("fnstcw %0" : "=m"(cw_after));
	ASSERT_EQUAL(cw_24, cw_after);
	ASSERT_DBL_NEAR_TOL(sqrt(1.0 + ldexp(1.0, -30)), res_pair, DOUBLE_EPS);

	res_24 = BLASFUNC(dnrm2)(&n_zero, x, &incx);
	__asm__ __volatile__("fnstcw %0" : "=m"(cw_after));
	ASSERT_EQUAL(cw_24, cw_after);
	ASSERT_DBL_NEAR_TOL(0.0, res_24, DOUBLE_EPS);

	res_24 = BLASFUNC(dnrm2)(&n, x, &inc_zero);
	__asm__ __volatile__("fnstcw %0" : "=m"(cw_after));
	__asm__ __volatile__("fldcw %0" : : "m"(cw_orig));
	ASSERT_EQUAL(cw_24, cw_after);
}
#endif
#endif

#if defined(BUILD_COMPLEX16)
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
CTEST(dnrm2,dznrm2_x87_precision_control)
{
	int i;
	blasint n = 2 + 2048;
	blasint incx = 1;
	double x[(2 + 2048) * 2];
	unsigned short cw_orig = 0, cw_64 = 0, cw_53 = 0, cw_after = 0;
	double res_64, res_53;

	for (i = 0; i < 4; i++) x[i] = 1.0;
	for (i = 4; i < n * 2; i++) x[i] = ldexp(1.0, -27);

	__asm__ __volatile__("fnstcw %0" : "=m"(cw_orig));

	cw_64 = (unsigned short)(cw_orig | 0x0300u);
	__asm__ __volatile__("fldcw %0" : : "m"(cw_64));
	res_64 = BLASFUNC(dznrm2)(&n, x, &incx);

	cw_53 = (unsigned short)((cw_orig & ~0x0300u) | 0x0200u);
	__asm__ __volatile__("fldcw %0" : : "m"(cw_53));
	res_53 = BLASFUNC(dznrm2)(&n, x, &incx);
	__asm__ __volatile__("fnstcw %0" : "=m"(cw_after));
	__asm__ __volatile__("fldcw %0" : : "m"(cw_orig));

	ASSERT_EQUAL(cw_53, cw_after);
	ASSERT_DBL_NEAR_TOL(res_64, res_53, DOUBLE_EPS);
}
#endif
#endif

/* The AArch64 boundary pair from #6094 also exercises the real RVV
 * kernels. Check normal and reverse traversal with an unused gap. */
#if defined(CORE_RISCV64_ZVL128B) || defined(CORE_RISCV64_ZVL256B) || defined(CORE_X280)
#include <float.h>
#ifdef BUILD_DOUBLE
CTEST(dnrm2, rvv_finite_boundary)
{
    blasint n = 2, inc = 2;
    double x[] = {0x1.a681399499ad2p+1023, 0., 0x1.2131e6d880433p+1023};
    ASSERT_TRUE(BLASFUNC(dnrm2)(&n, x, &inc) == DBL_MAX);
    inc = -2;
    ASSERT_TRUE(BLASFUNC(dnrm2)(&n, x, &inc) == DBL_MAX);
    x[0] = x[2] = DBL_MAX;
    ASSERT_TRUE(BLASFUNC(dnrm2)(&n, x, &inc) > DBL_MAX);
}
#endif
#ifdef BUILD_SINGLE
CTEST(snrm2, rvv_finite_boundary)
{
    blasint n = 2, inc = 1;
    float x[] = {0x1.800008p+127f, 0x1.52a7eep+127f};
    ASSERT_TRUE(BLASFUNC(snrm2)(&n, x, &inc) == FLT_MAX);
#if defined(__riscv) && defined(__riscv_flen)
    /* The exact norm lies just below FLT_MAX, even RUP stays finite. */
    unsigned int saved;
    float value;
    __asm__ volatile ("frcsr %0" : "=r"(saved) : : "memory");
    __asm__ volatile ("fsrmi 3" : : : "memory");
    value = BLASFUNC(snrm2)(&n, x, &inc);
    __asm__ volatile ("fscsr %0" : : "r"(saved) : "memory");
    ASSERT_TRUE(value == FLT_MAX);
#endif
    inc = -1;
    ASSERT_TRUE(BLASFUNC(snrm2)(&n, x, &inc) == FLT_MAX);
    x[0] = x[1] = FLT_MAX;
    ASSERT_TRUE(BLASFUNC(snrm2)(&n, x, &inc) > FLT_MAX);
}
#endif
#ifdef BUILD_DOUBLE
#if defined(__riscv) && defined(__riscv_flen) && defined(BUILD_DOUBLE)
CTEST(dnrm2, rvv_exact_flags)
{
    /* The scaled ratio 5/12 is inexact. Its 5:12:13 norm is exact. */
    blasint n = 2, inc = 1;
    double x[] = {0x1.4p+1022, 0x1.8p+1023};
    unsigned int saved, after;
    double value;
    __asm__ volatile ("frcsr %0" : "=r"(saved) : : "memory");
    __asm__ volatile ("fscsr %0" : : "r"(24u) : "memory"); /* RNE, NV and DZ */
    value = BLASFUNC(dnrm2)(&n, x, &inc);
    __asm__ volatile ("fscsr %0, %1" : "=r"(after) : "r"(saved) : "memory");
    ASSERT_TRUE(value == 0x1.ap+1023);
    ASSERT_TRUE(after == 24u);
}

CTEST(dnrm2, rvv_rmm_midpoint)
{
    /* Exact norm of a 3:4 pair, halfway between doubles. */
    blasint n = 2, inc = 1;
    double x[] = {0x1.8000000000003p+1022, 0x1.0000000000002p+1023};
    unsigned int saved;
    double value;
    __asm__ volatile ("frcsr %0" : "=r"(saved) : : "memory");
    __asm__ volatile ("fsrmi 4" : : : "memory");
    value = BLASFUNC(dnrm2)(&n, x, &inc);
    __asm__ volatile ("fscsr %0" : : "r"(saved) : "memory");
    ASSERT_TRUE(value == 0x1.4000000000003p+1023);
}
#endif
#endif
#endif

/* Negative increments are supported by the public NRM2 interfaces. Keep
   complex RVV byte strides signed when the wrapper starts at the last item. */
#if !defined(NO_CBLAS) && (defined(BUILD_COMPLEX) || defined(BUILD_COMPLEX16))
#include "cblas.h"
#endif

#if defined(BUILD_COMPLEX)
static void check_cnrm2_stride(int c_api, blasint increment) {
    blasint n = 3;
    float x[10] = {3.0f, 4.0f, 0.0f, 0.0f, 0.0f,
                   0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float result;
    (void)c_api;
#ifndef NO_CBLAS
    if (c_api) result = cblas_scnrm2(n, x, increment);
    else
#endif
    result = BLASFUNC(scnrm2)(&n, x, &increment);
    ASSERT_TRUE(result >= -FLT_MAX && result <= FLT_MAX);
    ASSERT_DBL_NEAR_TOL(5.0, result, SINGLE_EPS);
}
CTEST(cnrm2, negative_unit_fortran) { check_cnrm2_stride(0, -1); }
CTEST(cnrm2, negative_nonunit_fortran) { check_cnrm2_stride(0, -2); }
CTEST(cnrm2, positive_nonunit_fortran) { check_cnrm2_stride(0, 2); }
#ifndef NO_CBLAS
CTEST(cnrm2, negative_unit_cblas) { check_cnrm2_stride(1, -1); }
CTEST(cnrm2, negative_nonunit_cblas) { check_cnrm2_stride(1, -2); }
CTEST(cnrm2, positive_nonunit_cblas) { check_cnrm2_stride(1, 2); }
#endif
#endif

#if defined(BUILD_COMPLEX16)
static void check_znrm2_stride(int c_api, blasint increment) {
    blasint n = 3;
    double x[10] = {3.0, 4.0, 0.0, 0.0, 0.0,
                    0.0, 0.0, 0.0, 0.0, 0.0};
    double result;
    (void)c_api;
#ifndef NO_CBLAS
    if (c_api) result = cblas_dznrm2(n, x, increment);
    else
#endif
    result = BLASFUNC(dznrm2)(&n, x, &increment);
    ASSERT_TRUE(result >= -DBL_MAX && result <= DBL_MAX);
    ASSERT_DBL_NEAR_TOL(5.0, result, DOUBLE_EPS);
}
CTEST(znrm2, negative_unit_fortran) { check_znrm2_stride(0, -1); }
CTEST(znrm2, negative_nonunit_fortran) { check_znrm2_stride(0, -2); }
CTEST(znrm2, positive_nonunit_fortran) { check_znrm2_stride(0, 2); }
#ifndef NO_CBLAS
CTEST(znrm2, negative_unit_cblas) { check_znrm2_stride(1, -1); }
CTEST(znrm2, negative_nonunit_cblas) { check_znrm2_stride(1, -2); }
CTEST(znrm2, positive_nonunit_cblas) { check_znrm2_stride(1, 2); }
#endif
#endif
