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

/* AVX2+FMA small-matrix SGEMM for the transposed cases (column major),
 * included by sgemm_small_kernel_{nt,tn,tt}_zen.c:
 *   TRANS_NT: C = alpha * A    * B**T + beta * C
 *   TRANS_TN: C = alpha * A**T * B    + beta * C
 *   TRANS_TT: C = alpha * A**T * B**T + beta * C
 * Same register blocking as sgemm_small_kernel_nn_zen.c: C is computed in
 * strips of 16 rows (two YMM: 16x6, 16x4, 16x2, 16x1 tiles) or 8 rows (one
 * YMM: 8x8, 8x4, 8x2, 8x1 tiles) and elements of op(B) are broadcast with
 * vbroadcastss.
 * The tiles read op(A) with unit stride along M. NT full strips read A in
 * place. TN/TT strips (4x4 in-register transposes) and the NT M tail are
 * first copied into a 4 KB stack buffer, 64 (16-row strips) or 128 (8-row
 * strips) values of K at a time; K blocks after the first accumulate into C.
 */

#if defined(__AVX2__) && \
    ((defined(__GNUC__) && !defined(__clang__) && __GNUC__ >= 6) || \
     (defined(__clang__) && __clang_major__ >= 9) || \
     defined(_MSC_VER))

#include "common.h"
#include <immintrin.h>
#include <stdint.h>

#if defined(__GNUC__) || defined(__clang__)
#define ZEN_AVX2_FMA __attribute__((target("avx2,fma")))
#else
#define ZEN_AVX2_FMA
#endif

#if defined(TRANS_TN) || defined(TRANS_TT)
#define PACK_A
#endif

/* op(B)(k, j) is B[j + k * ldb] for NT/TT and B[k + j * ldb] for TN */
#if defined(TRANS_NT) || defined(TRANS_TT)
#define B_COL(j) (j)
#define B_ROW(k) ((k) * ldb)
#else
#define B_COL(j) ((j) * ldb)
#define B_ROW(k) (k)
#endif

/* packed strip: 16 rows x SGEMM_ZEN_KC (or 8 rows x 2 * SGEMM_ZEN_KC)
 * floats = 4 KB of stack */
#define SGEMM_ZEN_KC 64

static const int32_t sgemm_zen_t_mask[16] = {
	-1, -1, -1, -1, -1, -1, -1, -1,
	 0,  0,  0,  0,  0,  0,  0,  0
};

/* first n (1..8) lanes set */
#define LANE_MASK(n) _mm256_loadu_si256((const __m256i *)(sgemm_zen_t_mask + 8 - (n)))

/* c[0..r-1] = alpha * acc, plus vb * c when rd (rd is 0 only for beta == 0
 * on the first K block, so C is never read then). Partial columns (r < 8)
 * are written with plain 4/2/1-float stores: vmaskmovps stores are several
 * times slower on Zen. */
static inline ZEN_AVX2_FMA void sgemm_zen_t_store(FLOAT *c, __m256 acc, __m256 va, __m256 vb,
		int rd, BLASLONG r, __m256i m)
{
	__m256 v = _mm256_mul_ps(va, acc);
	__m128 x;
	if (r == 8) {
		if (rd) v = _mm256_fmadd_ps(vb, _mm256_loadu_ps(c), v);
		_mm256_storeu_ps(c, v);
		return;
	}
	if (rd) v = _mm256_fmadd_ps(vb, _mm256_maskload_ps(c, m), v);
	x = _mm256_castps256_ps128(v);
	if (r >= 4) {
		_mm_storeu_ps(c, x);
		x = _mm256_extractf128_ps(v, 1);
		c += 4; r -= 4;
	}
	if (r >= 2) {
		_mm_storel_pi((__m64 *)c, x);
		x = _mm_movehl_ps(x, x);
		c += 2; r -= 2;
	}
	if (r) _mm_store_ss(c, x);
}

/* The tile macros below use the tile's locals: a0 (a1), t, bp, C, ldc, rows,
 * va, vb, rd and m. */
#define TILE_ARGS BLASLONG kc, const FLOAT *ap, BLASLONG lda, const FLOAT *bp, BLASLONG ldb, \
	FLOAT *C, BLASLONG ldc, FLOAT alpha, FLOAT vbs, int rd, BLASLONG rows

/* 16-row tiles: a0, a1 hold rows 0..7 and 8..15 of op(A)(:, k) */
#define FMA16(x, y, b) t = _mm256_broadcast_ss(b); \
	x = _mm256_fmadd_ps(a0, t, x); y = _mm256_fmadd_ps(a1, t, y);
#define STORE16_INIT \
	__m256 va = _mm256_set1_ps(alpha), vb = _mm256_set1_ps(vbs); \
	__m256i m = LANE_MASK(rows - 8);
#define STORE16(c, x, y) \
	sgemm_zen_t_store(C + (c) * ldc,     x, va, vb, rd, 8,        m); \
	sgemm_zen_t_store(C + (c) * ldc + 8, y, va, vb, rd, rows - 8, m);

static ZEN_AVX2_FMA void sgemm_zen_t_16x6(TILE_ARGS)
{
	__m256 x0 = _mm256_setzero_ps(), y0 = _mm256_setzero_ps();
	__m256 x1 = _mm256_setzero_ps(), y1 = _mm256_setzero_ps();
	__m256 x2 = _mm256_setzero_ps(), y2 = _mm256_setzero_ps();
	__m256 x3 = _mm256_setzero_ps(), y3 = _mm256_setzero_ps();
	__m256 x4 = _mm256_setzero_ps(), y4 = _mm256_setzero_ps();
	__m256 x5 = _mm256_setzero_ps(), y5 = _mm256_setzero_ps();
	BLASLONG k;
	for (k = 0; k < kc; k++) {
		__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_loadu_ps(ap + 8), t;
		FMA16(x0, y0, bp + B_COL(0)) FMA16(x1, y1, bp + B_COL(1))
		FMA16(x2, y2, bp + B_COL(2)) FMA16(x3, y3, bp + B_COL(3))
		FMA16(x4, y4, bp + B_COL(4)) FMA16(x5, y5, bp + B_COL(5))
		ap += lda; bp += B_ROW(1);
	}
	STORE16_INIT
	STORE16(0, x0, y0) STORE16(1, x1, y1) STORE16(2, x2, y2)
	STORE16(3, x3, y3) STORE16(4, x4, y4) STORE16(5, x5, y5)
}

static ZEN_AVX2_FMA void sgemm_zen_t_16x4(TILE_ARGS)
{
	__m256 x0 = _mm256_setzero_ps(), y0 = _mm256_setzero_ps();
	__m256 x1 = _mm256_setzero_ps(), y1 = _mm256_setzero_ps();
	__m256 x2 = _mm256_setzero_ps(), y2 = _mm256_setzero_ps();
	__m256 x3 = _mm256_setzero_ps(), y3 = _mm256_setzero_ps();
	BLASLONG k;
	for (k = 0; k < kc; k++) {
		__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_loadu_ps(ap + 8), t;
		FMA16(x0, y0, bp + B_COL(0)) FMA16(x1, y1, bp + B_COL(1))
		FMA16(x2, y2, bp + B_COL(2)) FMA16(x3, y3, bp + B_COL(3))
		ap += lda; bp += B_ROW(1);
	}
	STORE16_INIT
	STORE16(0, x0, y0) STORE16(1, x1, y1) STORE16(2, x2, y2) STORE16(3, x3, y3)
}

/* two K steps per iteration on separate accumulators to hide FMA latency */
static ZEN_AVX2_FMA void sgemm_zen_t_16x2(TILE_ARGS)
{
	__m256 x0 = _mm256_setzero_ps(), y0 = _mm256_setzero_ps();
	__m256 x1 = _mm256_setzero_ps(), y1 = _mm256_setzero_ps();
	__m256 p0 = _mm256_setzero_ps(), q0 = _mm256_setzero_ps();
	__m256 p1 = _mm256_setzero_ps(), q1 = _mm256_setzero_ps();
	BLASLONG k = 0;
	for (; k + 1 < kc; k += 2) {
		__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_loadu_ps(ap + 8), t;
		FMA16(x0, y0, bp + B_COL(0)) FMA16(x1, y1, bp + B_COL(1))
		ap += lda; bp += B_ROW(1);
		a0 = _mm256_loadu_ps(ap); a1 = _mm256_loadu_ps(ap + 8);
		FMA16(p0, q0, bp + B_COL(0)) FMA16(p1, q1, bp + B_COL(1))
		ap += lda; bp += B_ROW(1);
	}
	if (k < kc) {
		__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_loadu_ps(ap + 8), t;
		FMA16(x0, y0, bp + B_COL(0)) FMA16(x1, y1, bp + B_COL(1))
	}
	x0 = _mm256_add_ps(x0, p0); y0 = _mm256_add_ps(y0, q0);
	x1 = _mm256_add_ps(x1, p1); y1 = _mm256_add_ps(y1, q1);
	STORE16_INIT
	STORE16(0, x0, y0) STORE16(1, x1, y1)
}

static ZEN_AVX2_FMA void sgemm_zen_t_16x1(TILE_ARGS)
{
	__m256 x0 = _mm256_setzero_ps(), y0 = _mm256_setzero_ps();
	__m256 p0 = _mm256_setzero_ps(), q0 = _mm256_setzero_ps();
	BLASLONG k = 0;
	for (; k + 1 < kc; k += 2) {
		__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_loadu_ps(ap + 8), t;
		FMA16(x0, y0, bp)
		ap += lda; bp += B_ROW(1);
		a0 = _mm256_loadu_ps(ap); a1 = _mm256_loadu_ps(ap + 8);
		FMA16(p0, q0, bp)
		ap += lda; bp += B_ROW(1);
	}
	if (k < kc) {
		__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_loadu_ps(ap + 8), t;
		FMA16(x0, y0, bp)
	}
	x0 = _mm256_add_ps(x0, p0); y0 = _mm256_add_ps(y0, q0);
	STORE16_INIT
	STORE16(0, x0, y0)
}

/* 8-row tiles: a0 holds rows 0..7 of op(A)(:, k) */
#define FMA8(x, b) x = _mm256_fmadd_ps(a0, _mm256_broadcast_ss(b), x);
#define STORE8_INIT \
	__m256 va = _mm256_set1_ps(alpha), vb = _mm256_set1_ps(vbs); \
	__m256i m = LANE_MASK(rows);
#define STORE8(c, x) sgemm_zen_t_store(C + (c) * ldc, x, va, vb, rd, rows, m);

static ZEN_AVX2_FMA void sgemm_zen_t_8x8(TILE_ARGS)
{
	__m256 x0 = _mm256_setzero_ps(), x1 = _mm256_setzero_ps();
	__m256 x2 = _mm256_setzero_ps(), x3 = _mm256_setzero_ps();
	__m256 x4 = _mm256_setzero_ps(), x5 = _mm256_setzero_ps();
	__m256 x6 = _mm256_setzero_ps(), x7 = _mm256_setzero_ps();
	BLASLONG k;
	for (k = 0; k < kc; k++) {
		__m256 a0 = _mm256_loadu_ps(ap);
		FMA8(x0, bp + B_COL(0)) FMA8(x1, bp + B_COL(1))
		FMA8(x2, bp + B_COL(2)) FMA8(x3, bp + B_COL(3))
		FMA8(x4, bp + B_COL(4)) FMA8(x5, bp + B_COL(5))
		FMA8(x6, bp + B_COL(6)) FMA8(x7, bp + B_COL(7))
		ap += lda; bp += B_ROW(1);
	}
	STORE8_INIT
	STORE8(0, x0) STORE8(1, x1) STORE8(2, x2) STORE8(3, x3)
	STORE8(4, x4) STORE8(5, x5) STORE8(6, x6) STORE8(7, x7)
}

static ZEN_AVX2_FMA void sgemm_zen_t_8x4(TILE_ARGS)
{
	__m256 x0 = _mm256_setzero_ps(), x1 = _mm256_setzero_ps();
	__m256 x2 = _mm256_setzero_ps(), x3 = _mm256_setzero_ps();
	__m256 p0 = _mm256_setzero_ps(), p1 = _mm256_setzero_ps();
	__m256 p2 = _mm256_setzero_ps(), p3 = _mm256_setzero_ps();
	BLASLONG k = 0;
	for (; k + 1 < kc; k += 2) {
		__m256 a0 = _mm256_loadu_ps(ap);
		FMA8(x0, bp + B_COL(0)) FMA8(x1, bp + B_COL(1))
		FMA8(x2, bp + B_COL(2)) FMA8(x3, bp + B_COL(3))
		ap += lda; bp += B_ROW(1);
		a0 = _mm256_loadu_ps(ap);
		FMA8(p0, bp + B_COL(0)) FMA8(p1, bp + B_COL(1))
		FMA8(p2, bp + B_COL(2)) FMA8(p3, bp + B_COL(3))
		ap += lda; bp += B_ROW(1);
	}
	if (k < kc) {
		__m256 a0 = _mm256_loadu_ps(ap);
		FMA8(x0, bp + B_COL(0)) FMA8(x1, bp + B_COL(1))
		FMA8(x2, bp + B_COL(2)) FMA8(x3, bp + B_COL(3))
	}
	x0 = _mm256_add_ps(x0, p0); x1 = _mm256_add_ps(x1, p1);
	x2 = _mm256_add_ps(x2, p2); x3 = _mm256_add_ps(x3, p3);
	STORE8_INIT
	STORE8(0, x0) STORE8(1, x1) STORE8(2, x2) STORE8(3, x3)
}

static ZEN_AVX2_FMA void sgemm_zen_t_8x2(TILE_ARGS)
{
	__m256 x0 = _mm256_setzero_ps(), x1 = _mm256_setzero_ps();
	__m256 p0 = _mm256_setzero_ps(), p1 = _mm256_setzero_ps();
	BLASLONG k = 0;
	for (; k + 1 < kc; k += 2) {
		__m256 a0 = _mm256_loadu_ps(ap);
		FMA8(x0, bp + B_COL(0)) FMA8(x1, bp + B_COL(1))
		ap += lda; bp += B_ROW(1);
		a0 = _mm256_loadu_ps(ap);
		FMA8(p0, bp + B_COL(0)) FMA8(p1, bp + B_COL(1))
		ap += lda; bp += B_ROW(1);
	}
	if (k < kc) {
		__m256 a0 = _mm256_loadu_ps(ap);
		FMA8(x0, bp + B_COL(0)) FMA8(x1, bp + B_COL(1))
	}
	x0 = _mm256_add_ps(x0, p0); x1 = _mm256_add_ps(x1, p1);
	STORE8_INIT
	STORE8(0, x0) STORE8(1, x1)
}

static ZEN_AVX2_FMA void sgemm_zen_t_8x1(TILE_ARGS)
{
	__m256 x0 = _mm256_setzero_ps(), p0 = _mm256_setzero_ps();
	BLASLONG k = 0;
	for (; k + 1 < kc; k += 2) {
		__m256 a0 = _mm256_loadu_ps(ap);
		FMA8(x0, bp)
		ap += lda; bp += B_ROW(1);
		a0 = _mm256_loadu_ps(ap);
		FMA8(p0, bp)
		ap += lda; bp += B_ROW(1);
	}
	if (k < kc) {
		__m256 a0 = _mm256_loadu_ps(ap);
		FMA8(x0, bp)
	}
	x0 = _mm256_add_ps(x0, p0);
	STORE8_INIT
	STORE8(0, x0)
}

/* C(0:rows, 0:N) (+)= alpha * op(A)(0:rows, 0:kc) * op(B)(0:kc, 0:N), where
 * op(A) has unit stride along M and w (16 or 8) readable rows */
static ZEN_AVX2_FMA void sgemm_zen_t_strip(BLASLONG w, BLASLONG rows, BLASLONG N, BLASLONG kc,
		const FLOAT *ap, BLASLONG lda, const FLOAT *B, BLASLONG ldb,
		FLOAT *C, BLASLONG ldc, FLOAT alpha, FLOAT vbs, int rd)
{
	BLASLONG j = 0;
	if (w == 16) {
		for (; j + 5 < N; j += 6)
			sgemm_zen_t_16x6(kc, ap, lda, B + B_COL(j), ldb, C + j * ldc, ldc, alpha, vbs, rd, rows);
		if (j + 3 < N) {
			sgemm_zen_t_16x4(kc, ap, lda, B + B_COL(j), ldb, C + j * ldc, ldc, alpha, vbs, rd, rows);
			j += 4;
		}
		if (j + 1 < N) {
			sgemm_zen_t_16x2(kc, ap, lda, B + B_COL(j), ldb, C + j * ldc, ldc, alpha, vbs, rd, rows);
			j += 2;
		}
		if (j < N)
			sgemm_zen_t_16x1(kc, ap, lda, B + B_COL(j), ldb, C + j * ldc, ldc, alpha, vbs, rd, rows);
	} else {
		for (; j + 7 < N; j += 8)
			sgemm_zen_t_8x8(kc, ap, lda, B + B_COL(j), ldb, C + j * ldc, ldc, alpha, vbs, rd, rows);
		if (j + 3 < N) {
			sgemm_zen_t_8x4(kc, ap, lda, B + B_COL(j), ldb, C + j * ldc, ldc, alpha, vbs, rd, rows);
			j += 4;
		}
		if (j + 1 < N) {
			sgemm_zen_t_8x2(kc, ap, lda, B + B_COL(j), ldb, C + j * ldc, ldc, alpha, vbs, rd, rows);
			j += 2;
		}
		if (j < N)
			sgemm_zen_t_8x1(kc, ap, lda, B + B_COL(j), ldb, C + j * ldc, ldc, alpha, vbs, rd, rows);
	}
}

#ifdef PACK_A
/* 4x4 transposes of op(A)(ii..ii+7, k..k+3) = A[k + i * lda]. Rows past n
 * repeat the last row: their lanes are computed but never stored. K lanes
 * past the end are not read. */
#define PACK_LOAD4(q, r) _mm256_insertf128_ps(_mm256_castps128_ps256(q(p[r] + k)), q(p[r + 4] + k), 1)
#define PACK_T4(q) \
	r0 = PACK_LOAD4(q, 0); r1 = PACK_LOAD4(q, 1); \
	r2 = PACK_LOAD4(q, 2); r3 = PACK_LOAD4(q, 3); \
	t0 = _mm256_unpacklo_ps(r0, r1); t1 = _mm256_unpackhi_ps(r0, r1); \
	t2 = _mm256_unpacklo_ps(r2, r3); t3 = _mm256_unpackhi_ps(r2, r3); \
	r0 = _mm256_shuffle_ps(t0, t2, 0x44); r1 = _mm256_shuffle_ps(t0, t2, 0xEE); \
	r2 = _mm256_shuffle_ps(t1, t3, 0x44); r3 = _mm256_shuffle_ps(t1, t3, 0xEE);
#define LOADU4(x) _mm_loadu_ps(x)
#define LOADM4(x) _mm_maskload_ps((x), km)

/* buf[i + w * k] = A[k + i * lda] for i < rows */
static ZEN_AVX2_FMA void sgemm_zen_t_pack(BLASLONG rows, BLASLONG w, BLASLONG kc,
		const FLOAT *A, BLASLONG lda, FLOAT *buf)
{
	BLASLONG ii, k, r;
	for (ii = 0; ii < w; ii += 8) {
		BLASLONG n = rows - ii < 8 ? rows - ii : 8;	/* 1..8 */
		const FLOAT *p[8];
		FLOAT *dst = buf + ii;
		__m256 r0, r1, r2, r3, t0, t1, t2, t3;
		for (r = 0; r < 8; r++)
			p[r] = A + (ii + (r < n ? r : n - 1)) * lda;
		for (k = 0; k + 3 < kc; k += 4) {
			PACK_T4(LOADU4)
			_mm256_storeu_ps(dst + w * (k + 0), r0);
			_mm256_storeu_ps(dst + w * (k + 1), r1);
			_mm256_storeu_ps(dst + w * (k + 2), r2);
			_mm256_storeu_ps(dst + w * (k + 3), r3);
		}
		if (k < kc) {
			__m128i km = _mm256_castsi256_si128(LANE_MASK(kc - k));
			PACK_T4(LOADM4)
			_mm256_storeu_ps(dst + w * k, r0);
			if (k + 1 < kc) _mm256_storeu_ps(dst + w * (k + 1), r1);
			if (k + 2 < kc) _mm256_storeu_ps(dst + w * (k + 2), r2);
		}
	}
}
#else
/* M tail of NT: buf[i + w * k] = A[i + k * lda] for i < rows (< w), else 0 */
static ZEN_AVX2_FMA void sgemm_zen_t_pack(BLASLONG rows, BLASLONG w, BLASLONG kc,
		const FLOAT *A, BLASLONG lda, FLOAT *buf)
{
	BLASLONG k;
	if (w == 16) {
		__m256i m = LANE_MASK(rows - 8);
		for (k = 0; k < kc; k++) {
			_mm256_storeu_ps(buf + 16 * k,     _mm256_loadu_ps(A + k * lda));
			_mm256_storeu_ps(buf + 16 * k + 8, _mm256_maskload_ps(A + k * lda + 8, m));
		}
	} else {
		__m256i m = LANE_MASK(rows);
		for (k = 0; k < kc; k++)
			_mm256_storeu_ps(buf + 8 * k, _mm256_maskload_ps(A + k * lda, m));
	}
}
#endif

#ifdef B0
ZEN_AVX2_FMA int CNAME(BLASLONG M, BLASLONG N, BLASLONG K, IFLOAT *A, BLASLONG lda, FLOAT alpha, IFLOAT *B, BLASLONG ldb, FLOAT *C, BLASLONG ldc)
#else
ZEN_AVX2_FMA int CNAME(BLASLONG M, BLASLONG N, BLASLONG K, IFLOAT *A, BLASLONG lda, FLOAT alpha, IFLOAT *B, BLASLONG ldb, FLOAT beta, FLOAT *C, BLASLONG ldc)
#endif
{
	FLOAT raw[16 * SGEMM_ZEN_KC + 16];
	FLOAT *buf = (FLOAT *)(((uintptr_t)raw + 63) & ~(uintptr_t)63);
#ifdef B0
	/* beta == 0: C is written, not read, by the first K block */
	FLOAT beta0 = ONE;
	int rd0 = 0;
#else
	FLOAT beta0 = beta;
	int rd0 = 1;
#endif
	BLASLONG i, k0;

	for (i = 0; i < M; i += 16) {
		BLASLONG rows = M - i < 16 ? M - i : 16;
		BLASLONG w = rows > 8 ? 16 : 8;
		BLASLONG kb = 16 * SGEMM_ZEN_KC / w;	/* K block that fills buf */
#ifndef PACK_A
		if (rows == w) {
			/* NT full strip: op(A) = A already has unit stride along M */
			sgemm_zen_t_strip(w, rows, N, K, A + i, lda, B, ldb, C + i, ldc, alpha, beta0, rd0);
			continue;
		}
#endif
		k0 = 0;
		do {	/* once for K == 0 too, so C still gets beta * C */
			BLASLONG kc = K - k0 < kb ? K - k0 : kb;
#ifdef PACK_A
			sgemm_zen_t_pack(rows, w, kc, A + i * lda + k0, lda, buf);
#else
			sgemm_zen_t_pack(rows, w, kc, A + i + k0 * lda, lda, buf);
#endif
			sgemm_zen_t_strip(w, rows, N, kc, buf, w, B + B_ROW(k0), ldb, C + i, ldc, alpha,
					k0 ? ONE : beta0, k0 ? 1 : rd0);
			k0 += kb;
		} while (k0 < K);
	}
	return 0;
}

#else
#if defined(TRANS_NT)
#include "../generic/gemm_small_matrix_kernel_nt.c"
#elif defined(TRANS_TN)
#include "../generic/gemm_small_matrix_kernel_tn.c"
#else
#include "../generic/gemm_small_matrix_kernel_tt.c"
#endif
#endif
