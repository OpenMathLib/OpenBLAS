/***************************************************************************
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
derived from this software without specific prior written permission.
THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE OPENBLAS PROJECT OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE
USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*****************************************************************************/

#include "common.h"
#include <float.h>
#include <arm_neon.h>

/* Two numbers of x in double precision. The next two are at x + 2 * inc_x,
 * both for real and for complex x. */
static inline __attribute__((always_inline))
float64x2_t load2(const FLOAT *x, BLASLONG inc_x)
{
#ifdef COMPLEX
	inc_x = 1;
#endif
#ifdef DOUBLE
	return inc_x == 1 ? vld1q_f64(x) : vcombine_f64(vld1_f64(x), vld1_f64(x + inc_x));
#else
	return vcvt_f64_f32(inc_x == 1 ? vld1_f32(x) :
		vzip1_f32(vld1_dup_f32(x), vld1_dup_f32(x + inc_x)));
#endif
}

#ifdef DOUBLE

/* s += v * v, and the rounding error of this is added to e. */
#define ADD_SQUARE(s, e, v) do { \
	float64x2_t sum_ = vfmaq_f64(s, v, v); \
	float64x2_t part_ = vsubq_f64(s, sum_); /* about -v * v */ \
	e = vaddq_f64(e, vaddq_f64(vfmaq_f64(part_, v, v), \
		vsubq_f64(s, vaddq_f64(sum_, part_)))); \
	s = sum_; \
} while (0)

/* s += t, and the rounding error of this is added to e. */
#define ADD(s, e, t) do { \
	__typeof__(s) sum_ = s + t; \
	__typeof__(s) part_ = s - sum_; /* about -t */ \
	e += (t + part_) + (s - (sum_ + part_)); \
	s = sum_; \
} while (0)

/* The sum of the squares of scale * x is the returned number + *low. */
static inline __attribute__((always_inline))
double sum_squares(BLASLONG n, const double *x, BLASLONG inc_x, double scale, double *low)
{
	float64x2_t s0 = vdupq_n_f64(0.), s1 = s0, e0 = s0, e1 = s0, v0, v1;
	double high, next;
	BLASLONG i = 0;

#ifdef COMPLEX
	n *= 2;
#endif
	if (n >= 4) {
		for (; i + 4 <= n; i += 4) {
			v0 = vmulq_n_f64(load2(x, inc_x), scale);
			v1 = vmulq_n_f64(load2(x + 2 * inc_x, inc_x), scale);
			ADD_SQUARE(s0, e0, v0);
			ADD_SQUARE(s1, e1, v1);
			x += 4 * inc_x;
		}
		e0 = vaddq_f64(e0, e1);
		ADD(s0, e0, s1);
	}
	if (n & 2) {
		v0 = vmulq_n_f64(load2(x, inc_x), scale);
		ADD_SQUARE(s0, e0, v0);
		x += 2 * inc_x;
	}
	if (n & 1) {
		v0 = vsetq_lane_f64(*x * scale, vdupq_n_f64(0.), 0);
		ADD_SQUARE(s0, e0, v0);
	}
	high = vgetq_lane_f64(s0, 0);
	next = vgetq_lane_f64(s0, 1);
	*low = vaddvq_f64(e0);
	ADD(high, *low, next);
	return high;
}

/* Without a division for each number, and still the correctly rounded norm
 * except in very rare cases: the sum has about twice the working precision. */
double CNAME(BLASLONG n, double *x, BLASLONG inc_x)
{
	double high, low, root, inverse, scale = 1.;

	if (n <= 0 || inc_x == 0) return 0.;

	if (inc_x == 1)
		high = sum_squares(n, x, 1, 1., &low);
	else
		high = sum_squares(n, x, inc_x, 1., &low);

	if (!(high >= 0x1p-900 && high <= 0x1p1000)) {
		/* Squares may have left the range of double. */
		scale = high < 1. ? 0x1p600 : 0x1p-600;
		high = sum_squares(n, x, inc_x, scale, &low);
		if (!(high > 0. && high <= DBL_MAX)) return high; /* 0, Inf, NaN */
	}

	/* One Newton step for the root, which needs 1 / root to a few digits. */
	root = sqrt(high);
	inverse = vrsqrted_f64(high);
	inverse *= vrsqrtsd_f64(high * inverse, inverse);
	root += .5 * inverse * (fma(-root, root, high) + low);
	return scale == 1. ? root : root / scale;
}

#else

/* In double precision the squares are exact and cannot overflow. */
static inline __attribute__((always_inline))
double sum_squares(BLASLONG n, const float *x, BLASLONG inc_x)
{
	float64x2_t s0 = vdupq_n_f64(0.), s1 = s0, s2 = s0, s3 = s0, v;
	BLASLONG i;

#ifdef COMPLEX
	n *= 2;
#endif
	for (i = n / 8; i > 0; i--) {
		v = load2(x, inc_x);
		s0 = vfmaq_f64(s0, v, v);
		v = load2(x + 2 * inc_x, inc_x);
		s1 = vfmaq_f64(s1, v, v);
		v = load2(x + 4 * inc_x, inc_x);
		s2 = vfmaq_f64(s2, v, v);
		v = load2(x + 6 * inc_x, inc_x);
		s3 = vfmaq_f64(s3, v, v);
		x += 8 * inc_x;
	}
	for (i = (n & 7) / 2; i > 0; i--) {
		v = load2(x, inc_x);
		s0 = vfmaq_f64(s0, v, v);
		x += 2 * inc_x;
	}
	if (n & 1) {
		v = vsetq_lane_f64(*x, vdupq_n_f64(0.), 0);
		s1 = vfmaq_f64(s1, v, v);
	}
	return vaddvq_f64(vaddq_f64(vaddq_f64(s0, s1), vaddq_f64(s2, s3)));
}

float CNAME(BLASLONG n, float *x, BLASLONG inc_x)
{
	if (n <= 0 || inc_x == 0) return 0.f;

	return sqrt(inc_x == 1 ? sum_squares(n, x, 1) : sum_squares(n, x, inc_x));
}

#endif
