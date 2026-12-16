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

/* AVX2+FMA small-matrix NN SGEMM kernel tuned for AMD Zen and Intel Haswell+.
 * Uses 16x6 (12 YMM accumulators), 16x4 (4-way K-unrolled vbroadcastf128 +
 * vpermilps), and spill-free 8x8 / 4x8 microkernels, plus AVX2 masked-tail
 * variants (vpmaskmovps) so non-power-of-2 M (e.g. 15, 23, 31, 45, 50, 63)
 * executes in a single vectorized pass over B instead of 4 scalar/narrow passes.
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
#define ZEN_NOINLINE __attribute__((noinline))
#else
#define ZEN_AVX2_FMA
#define ZEN_NOINLINE
#endif

static const int32_t sgemm_zen_mask_tbl[16] = {
	-1, -1, -1, -1, -1, -1, -1, -1,
	 0,  0,  0,  0,  0,  0,  0,  0
};

#ifdef B0
#define STORE_YMM(cptr, acc, valpha, vbeta) \
	_mm256_storeu_ps((cptr), _mm256_mul_ps((acc), (valpha)))
#define STORE_YMM_M(cptr, acc, valpha, vbeta, mask) \
	_mm256_maskstore_ps((cptr), (mask), _mm256_mul_ps((acc), (valpha)))
#define STORE_XMM(cptr, acc, valpha, vbeta) \
	_mm_storeu_ps((cptr), _mm_mul_ps((acc), (valpha)))
#define STORE_XMM_M(cptr, acc, valpha, vbeta, mask) \
	_mm_maskstore_ps((cptr), (mask), _mm_mul_ps((acc), (valpha)))
#else
#define STORE_YMM(cptr, acc, valpha, vbeta) \
	_mm256_storeu_ps((cptr), _mm256_fmadd_ps((valpha), (acc), _mm256_mul_ps((vbeta), _mm256_loadu_ps((cptr)))))
#define STORE_YMM_M(cptr, acc, valpha, vbeta, mask) \
	_mm256_maskstore_ps((cptr), (mask), _mm256_fmadd_ps((valpha), (acc), _mm256_mul_ps((vbeta), _mm256_maskload_ps((cptr), (mask)))))
#define STORE_XMM(cptr, acc, valpha, vbeta) \
	_mm_storeu_ps((cptr), _mm_fmadd_ps((valpha), (acc), _mm_mul_ps((vbeta), _mm_loadu_ps((cptr)))))
#define STORE_XMM_M(cptr, acc, valpha, vbeta, mask) \
	_mm_maskstore_ps((cptr), (mask), _mm_fmadd_ps((valpha), (acc), _mm_mul_ps((vbeta), _mm_maskload_ps((cptr), (mask)))))
#endif

/* Standalone noinline 16x6 microkernel: 12 YMM accs + 2 A + 2 B = 16 YMMs (0 spills) */
static ZEN_NOINLINE ZEN_AVX2_FMA void sgemm_k16x6_zen(
	BLASLONG K, const FLOAT *A, BLASLONG lda, FLOAT alpha,
	const FLOAT *B, BLASLONG ldb,
#ifndef B0
	FLOAT beta,
#endif
	FLOAT *C, BLASLONG ldc)
{
	__m256 c00 = _mm256_setzero_ps(), c10 = _mm256_setzero_ps();
	__m256 c01 = _mm256_setzero_ps(), c11 = _mm256_setzero_ps();
	__m256 c02 = _mm256_setzero_ps(), c12 = _mm256_setzero_ps();
	__m256 c03 = _mm256_setzero_ps(), c13 = _mm256_setzero_ps();
	__m256 c04 = _mm256_setzero_ps(), c14 = _mm256_setzero_ps();
	__m256 c05 = _mm256_setzero_ps(), c15 = _mm256_setzero_ps();
	const FLOAT *b0 = B, *b1 = B + ldb, *b2 = B + 2 * ldb;
	const FLOAT *b3 = B + 3 * ldb, *b4 = B + 4 * ldb, *b5 = B + 5 * ldb;
	const FLOAT *ap = A;
	BLASLONG k = 0;
	for (; k + 1 < K; k += 2) {
		__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_loadu_ps(ap + 8); ap += lda;
		__m256 t0 = _mm256_broadcast_ss(b0 + k), t1 = _mm256_broadcast_ss(b1 + k);
		c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
		c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
		t0 = _mm256_broadcast_ss(b2 + k); t1 = _mm256_broadcast_ss(b3 + k);
		c02 = _mm256_fmadd_ps(a0, t0, c02); c12 = _mm256_fmadd_ps(a1, t0, c12);
		c03 = _mm256_fmadd_ps(a0, t1, c03); c13 = _mm256_fmadd_ps(a1, t1, c13);
		t0 = _mm256_broadcast_ss(b4 + k); t1 = _mm256_broadcast_ss(b5 + k);
		c04 = _mm256_fmadd_ps(a0, t0, c04); c14 = _mm256_fmadd_ps(a1, t0, c14);
		c05 = _mm256_fmadd_ps(a0, t1, c05); c15 = _mm256_fmadd_ps(a1, t1, c15);

		a0 = _mm256_loadu_ps(ap); a1 = _mm256_loadu_ps(ap + 8); ap += lda;
		t0 = _mm256_broadcast_ss(b0 + k + 1); t1 = _mm256_broadcast_ss(b1 + k + 1);
		c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
		c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
		t0 = _mm256_broadcast_ss(b2 + k + 1); t1 = _mm256_broadcast_ss(b3 + k + 1);
		c02 = _mm256_fmadd_ps(a0, t0, c02); c12 = _mm256_fmadd_ps(a1, t0, c12);
		c03 = _mm256_fmadd_ps(a0, t1, c03); c13 = _mm256_fmadd_ps(a1, t1, c13);
		t0 = _mm256_broadcast_ss(b4 + k + 1); t1 = _mm256_broadcast_ss(b5 + k + 1);
		c04 = _mm256_fmadd_ps(a0, t0, c04); c14 = _mm256_fmadd_ps(a1, t0, c14);
		c05 = _mm256_fmadd_ps(a0, t1, c05); c15 = _mm256_fmadd_ps(a1, t1, c15);
	}
	for (; k < K; ++k) {
		__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_loadu_ps(ap + 8); ap += lda;
		__m256 t0 = _mm256_broadcast_ss(b0 + k), t1 = _mm256_broadcast_ss(b1 + k);
		c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
		c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
		t0 = _mm256_broadcast_ss(b2 + k); t1 = _mm256_broadcast_ss(b3 + k);
		c02 = _mm256_fmadd_ps(a0, t0, c02); c12 = _mm256_fmadd_ps(a1, t0, c12);
		c03 = _mm256_fmadd_ps(a0, t1, c03); c13 = _mm256_fmadd_ps(a1, t1, c13);
		t0 = _mm256_broadcast_ss(b4 + k); t1 = _mm256_broadcast_ss(b5 + k);
		c04 = _mm256_fmadd_ps(a0, t0, c04); c14 = _mm256_fmadd_ps(a1, t0, c14);
		c05 = _mm256_fmadd_ps(a0, t1, c05); c15 = _mm256_fmadd_ps(a1, t1, c15);
	}
	__m256 valpha = _mm256_set1_ps(alpha);
#ifndef B0
	__m256 vbeta = _mm256_set1_ps(beta);
#else
	__m256 vbeta = _mm256_setzero_ps();
	(void)vbeta;
#endif
	STORE_YMM(C,             c00, valpha, vbeta); STORE_YMM(C + 8,         c10, valpha, vbeta);
	STORE_YMM(C + ldc,       c01, valpha, vbeta); STORE_YMM(C + ldc + 8,   c11, valpha, vbeta);
	STORE_YMM(C + 2*ldc,     c02, valpha, vbeta); STORE_YMM(C + 2*ldc + 8, c12, valpha, vbeta);
	STORE_YMM(C + 3*ldc,     c03, valpha, vbeta); STORE_YMM(C + 3*ldc + 8, c13, valpha, vbeta);
	STORE_YMM(C + 4*ldc,     c04, valpha, vbeta); STORE_YMM(C + 4*ldc + 8, c14, valpha, vbeta);
	STORE_YMM(C + 5*ldc,     c05, valpha, vbeta); STORE_YMM(C + 5*ldc + 8, c15, valpha, vbeta);
}

/* Standalone noinline 16x4 microkernel: 4-way K-unrolled vbroadcastf128 + vpermilps */
static ZEN_NOINLINE ZEN_AVX2_FMA void sgemm_k16x4_zen(
	BLASLONG K, const FLOAT *A, BLASLONG lda, FLOAT alpha,
	const FLOAT *B, BLASLONG ldb,
#ifndef B0
	FLOAT beta,
#endif
	FLOAT *C, BLASLONG ldc)
{
	__m256 c00 = _mm256_setzero_ps(), c10 = _mm256_setzero_ps();
	__m256 c01 = _mm256_setzero_ps(), c11 = _mm256_setzero_ps();
	__m256 c02 = _mm256_setzero_ps(), c12 = _mm256_setzero_ps();
	__m256 c03 = _mm256_setzero_ps(), c13 = _mm256_setzero_ps();
	const FLOAT *b0 = B, *b1 = B + ldb, *b2 = B + 2 * ldb, *b3 = B + 3 * ldb;
	const FLOAT *ap = A;
	BLASLONG k = 0;
	for (; k + 3 < K; k += 4) {
		__m256 bv0 = _mm256_broadcast_ps((const __m128 *)(b0 + k));
		__m256 bv1 = _mm256_broadcast_ps((const __m128 *)(b1 + k));
		__m256 bv2 = _mm256_broadcast_ps((const __m128 *)(b2 + k));
		__m256 bv3 = _mm256_broadcast_ps((const __m128 *)(b3 + k));
		__m256 a0, a1, t0, t1;

		a0 = _mm256_loadu_ps(ap); a1 = _mm256_loadu_ps(ap + 8); ap += lda;
		t0 = _mm256_permute_ps(bv0, 0x00); t1 = _mm256_permute_ps(bv1, 0x00);
		c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
		c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
		t0 = _mm256_permute_ps(bv2, 0x00); t1 = _mm256_permute_ps(bv3, 0x00);
		c02 = _mm256_fmadd_ps(a0, t0, c02); c12 = _mm256_fmadd_ps(a1, t0, c12);
		c03 = _mm256_fmadd_ps(a0, t1, c03); c13 = _mm256_fmadd_ps(a1, t1, c13);

		a0 = _mm256_loadu_ps(ap); a1 = _mm256_loadu_ps(ap + 8); ap += lda;
		t0 = _mm256_permute_ps(bv0, 0x55); t1 = _mm256_permute_ps(bv1, 0x55);
		c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
		c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
		t0 = _mm256_permute_ps(bv2, 0x55); t1 = _mm256_permute_ps(bv3, 0x55);
		c02 = _mm256_fmadd_ps(a0, t0, c02); c12 = _mm256_fmadd_ps(a1, t0, c12);
		c03 = _mm256_fmadd_ps(a0, t1, c03); c13 = _mm256_fmadd_ps(a1, t1, c13);

		a0 = _mm256_loadu_ps(ap); a1 = _mm256_loadu_ps(ap + 8); ap += lda;
		t0 = _mm256_permute_ps(bv0, 0xAA); t1 = _mm256_permute_ps(bv1, 0xAA);
		c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
		c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
		t0 = _mm256_permute_ps(bv2, 0xAA); t1 = _mm256_permute_ps(bv3, 0xAA);
		c02 = _mm256_fmadd_ps(a0, t0, c02); c12 = _mm256_fmadd_ps(a1, t0, c12);
		c03 = _mm256_fmadd_ps(a0, t1, c03); c13 = _mm256_fmadd_ps(a1, t1, c13);

		a0 = _mm256_loadu_ps(ap); a1 = _mm256_loadu_ps(ap + 8); ap += lda;
		t0 = _mm256_permute_ps(bv0, 0xFF); t1 = _mm256_permute_ps(bv1, 0xFF);
		c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
		c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
		t0 = _mm256_permute_ps(bv2, 0xFF); t1 = _mm256_permute_ps(bv3, 0xFF);
		c02 = _mm256_fmadd_ps(a0, t0, c02); c12 = _mm256_fmadd_ps(a1, t0, c12);
		c03 = _mm256_fmadd_ps(a0, t1, c03); c13 = _mm256_fmadd_ps(a1, t1, c13);
	}
	for (; k < K; ++k) {
		__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_loadu_ps(ap + 8); ap += lda;
		__m256 t0 = _mm256_broadcast_ss(b0 + k), t1 = _mm256_broadcast_ss(b1 + k);
		c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
		c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
		t0 = _mm256_broadcast_ss(b2 + k); t1 = _mm256_broadcast_ss(b3 + k);
		c02 = _mm256_fmadd_ps(a0, t0, c02); c12 = _mm256_fmadd_ps(a1, t0, c12);
		c03 = _mm256_fmadd_ps(a0, t1, c03); c13 = _mm256_fmadd_ps(a1, t1, c13);
	}
	__m256 valpha = _mm256_set1_ps(alpha);
#ifndef B0
	__m256 vbeta = _mm256_set1_ps(beta);
#else
	__m256 vbeta = _mm256_setzero_ps();
	(void)vbeta;
#endif
	STORE_YMM(C,             c00, valpha, vbeta); STORE_YMM(C + 8,         c10, valpha, vbeta);
	STORE_YMM(C + ldc,       c01, valpha, vbeta); STORE_YMM(C + ldc + 8,   c11, valpha, vbeta);
	STORE_YMM(C + 2*ldc,     c02, valpha, vbeta); STORE_YMM(C + 2*ldc + 8, c12, valpha, vbeta);
	STORE_YMM(C + 3*ldc,     c03, valpha, vbeta); STORE_YMM(C + 3*ldc + 8, c13, valpha, vbeta);
}

/* =========================================================================
 * Full 16-row strip (calls zero-spill noinline 16x6 / 16x4 + 16x3/2/1 tails)
 * ========================================================================= */
static ZEN_NOINLINE ZEN_AVX2_FMA void sgemm_strip_16_zen(
	BLASLONG N, BLASLONG K, const FLOAT *A, BLASLONG lda, FLOAT alpha,
	const FLOAT *B, BLASLONG ldb,
#ifndef B0
	FLOAT beta,
#endif
	FLOAT *C, BLASLONG ldc)
{
	__m256 valpha = _mm256_set1_ps(alpha);
#ifndef B0
	__m256 vbeta = _mm256_set1_ps(beta);
#else
	__m256 vbeta = _mm256_setzero_ps();
	(void)vbeta;
#endif
	BLASLONG j = 0;

	if ((N & 3) != 0 || N > 32) {
		for (; j + 5 < N; j += 6) {
#ifdef B0
			sgemm_k16x6_zen(K, A, lda, alpha, B + j * ldb, ldb, C + j * ldc, ldc);
#else
			sgemm_k16x6_zen(K, A, lda, alpha, B + j * ldb, ldb, beta, C + j * ldc, ldc);
#endif
		}
	}
	for (; j + 3 < N; j += 4) {
#ifdef B0
		sgemm_k16x4_zen(K, A, lda, alpha, B + j * ldb, ldb, C + j * ldc, ldc);
#else
		sgemm_k16x4_zen(K, A, lda, alpha, B + j * ldb, ldb, beta, C + j * ldc, ldc);
#endif
	}
	for (; j + 2 < N; j += 3) {
		__m256 c00 = _mm256_setzero_ps(), c10 = _mm256_setzero_ps();
		__m256 c01 = _mm256_setzero_ps(), c11 = _mm256_setzero_ps();
		__m256 c02 = _mm256_setzero_ps(), c12 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *b2 = b0 + 2 * ldb;
		const FLOAT *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_loadu_ps(ap + 8); ap += lda;
			__m256 t0 = _mm256_broadcast_ss(b0 + k), t1 = _mm256_broadcast_ss(b1 + k);
			c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
			c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
			t0 = _mm256_broadcast_ss(b2 + k);
			c02 = _mm256_fmadd_ps(a0, t0, c02); c12 = _mm256_fmadd_ps(a1, t0, c12);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM(cp,             c00, valpha, vbeta); STORE_YMM(cp + 8,         c10, valpha, vbeta);
		STORE_YMM(cp + ldc,       c01, valpha, vbeta); STORE_YMM(cp + ldc + 8,   c11, valpha, vbeta);
		STORE_YMM(cp + 2*ldc,     c02, valpha, vbeta); STORE_YMM(cp + 2*ldc + 8, c12, valpha, vbeta);
	}
	for (; j + 1 < N; j += 2) {
		__m256 c00 = _mm256_setzero_ps(), c10 = _mm256_setzero_ps();
		__m256 c01 = _mm256_setzero_ps(), c11 = _mm256_setzero_ps();
		__m256 d00 = _mm256_setzero_ps(), d10 = _mm256_setzero_ps();
		__m256 d01 = _mm256_setzero_ps(), d11 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb;
		const FLOAT *ap = A;
		BLASLONG k = 0;
		for (; k + 1 < K; k += 2) {
			__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_loadu_ps(ap + 8); ap += lda;
			__m256 t0 = _mm256_broadcast_ss(b0 + k), t1 = _mm256_broadcast_ss(b1 + k);
			c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
			c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
			a0 = _mm256_loadu_ps(ap); a1 = _mm256_loadu_ps(ap + 8); ap += lda;
			t0 = _mm256_broadcast_ss(b0 + k + 1); t1 = _mm256_broadcast_ss(b1 + k + 1);
			d00 = _mm256_fmadd_ps(a0, t0, d00); d10 = _mm256_fmadd_ps(a1, t0, d10);
			d01 = _mm256_fmadd_ps(a0, t1, d01); d11 = _mm256_fmadd_ps(a1, t1, d11);
		}
		for (; k < K; ++k) {
			__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_loadu_ps(ap + 8); ap += lda;
			__m256 t0 = _mm256_broadcast_ss(b0 + k), t1 = _mm256_broadcast_ss(b1 + k);
			c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
			c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM(cp,           _mm256_add_ps(c00, d00), valpha, vbeta);
		STORE_YMM(cp + 8,       _mm256_add_ps(c10, d10), valpha, vbeta);
		STORE_YMM(cp + ldc,     _mm256_add_ps(c01, d01), valpha, vbeta);
		STORE_YMM(cp + ldc + 8, _mm256_add_ps(c11, d11), valpha, vbeta);
	}
	for (; j < N; ++j) {
		__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps();
		__m256 d0 = _mm256_setzero_ps(), d1 = _mm256_setzero_ps();
		const FLOAT *ap = A, *bp = B + j * ldb;
		BLASLONG k = 0;
		for (; k + 1 < K; k += 2) {
			__m256 bv0 = _mm256_broadcast_ss(bp + k);
			c0 = _mm256_fmadd_ps(_mm256_loadu_ps(ap), bv0, c0);
			c1 = _mm256_fmadd_ps(_mm256_loadu_ps(ap + 8), bv0, c1);
			ap += lda;
			__m256 bv1 = _mm256_broadcast_ss(bp + k + 1);
			d0 = _mm256_fmadd_ps(_mm256_loadu_ps(ap), bv1, d0);
			d1 = _mm256_fmadd_ps(_mm256_loadu_ps(ap + 8), bv1, d1);
			ap += lda;
		}
		for (; k < K; ++k) {
			__m256 bv = _mm256_broadcast_ss(bp + k);
			c0 = _mm256_fmadd_ps(_mm256_loadu_ps(ap), bv, c0);
			c1 = _mm256_fmadd_ps(_mm256_loadu_ps(ap + 8), bv, c1);
			ap += lda;
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM(cp,     _mm256_add_ps(c0, d0), valpha, vbeta);
		STORE_YMM(cp + 8, _mm256_add_ps(c1, d1), valpha, vbeta);
	}
}

/* =========================================================================
 * Masked 9..15-row strip: 8 full rows + (rem - 8) masked rows in ONE pass!
 * Eliminates the 4-pass 8+4+2+1 tail on M=15, 31, 45, 63.
 * ========================================================================= */
static ZEN_NOINLINE ZEN_AVX2_FMA void sgemm_strip_9to15_zen(
	BLASLONG rem, BLASLONG N, BLASLONG K, const FLOAT *A, BLASLONG lda, FLOAT alpha,
	const FLOAT *B, BLASLONG ldb,
#ifndef B0
	FLOAT beta,
#endif
	FLOAT *C, BLASLONG ldc)
{
	__m256i mask = _mm256_loadu_si256((const __m256i *)(sgemm_zen_mask_tbl + 16 - rem));
	__m256 valpha = _mm256_set1_ps(alpha);
#ifndef B0
	__m256 vbeta = _mm256_set1_ps(beta);
#else
	__m256 vbeta = _mm256_setzero_ps();
	(void)vbeta;
#endif
	BLASLONG j = 0;

	for (; j + 5 < N; j += 6) {
		__m256 c00 = _mm256_setzero_ps(), c10 = _mm256_setzero_ps();
		__m256 c01 = _mm256_setzero_ps(), c11 = _mm256_setzero_ps();
		__m256 c02 = _mm256_setzero_ps(), c12 = _mm256_setzero_ps();
		__m256 c03 = _mm256_setzero_ps(), c13 = _mm256_setzero_ps();
		__m256 c04 = _mm256_setzero_ps(), c14 = _mm256_setzero_ps();
		__m256 c05 = _mm256_setzero_ps(), c15 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *b2 = b0 + 2 * ldb;
		const FLOAT *b3 = b0 + 3 * ldb, *b4 = b0 + 4 * ldb, *b5 = b0 + 5 * ldb;
		const FLOAT *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m256 a0 = _mm256_loadu_ps(ap);
			__m256 a1 = _mm256_maskload_ps(ap + 8, mask);
			ap += lda;
			__m256 t0 = _mm256_broadcast_ss(b0 + k), t1 = _mm256_broadcast_ss(b1 + k);
			c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
			c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
			t0 = _mm256_broadcast_ss(b2 + k); t1 = _mm256_broadcast_ss(b3 + k);
			c02 = _mm256_fmadd_ps(a0, t0, c02); c12 = _mm256_fmadd_ps(a1, t0, c12);
			c03 = _mm256_fmadd_ps(a0, t1, c03); c13 = _mm256_fmadd_ps(a1, t1, c13);
			t0 = _mm256_broadcast_ss(b4 + k); t1 = _mm256_broadcast_ss(b5 + k);
			c04 = _mm256_fmadd_ps(a0, t0, c04); c14 = _mm256_fmadd_ps(a1, t0, c14);
			c05 = _mm256_fmadd_ps(a0, t1, c05); c15 = _mm256_fmadd_ps(a1, t1, c15);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM(cp,         c00, valpha, vbeta); STORE_YMM_M(cp + 8,         c10, valpha, vbeta, mask);
		STORE_YMM(cp + ldc,   c01, valpha, vbeta); STORE_YMM_M(cp + ldc + 8,   c11, valpha, vbeta, mask);
		STORE_YMM(cp + 2*ldc, c02, valpha, vbeta); STORE_YMM_M(cp + 2*ldc + 8, c12, valpha, vbeta, mask);
		STORE_YMM(cp + 3*ldc, c03, valpha, vbeta); STORE_YMM_M(cp + 3*ldc + 8, c13, valpha, vbeta, mask);
		STORE_YMM(cp + 4*ldc, c04, valpha, vbeta); STORE_YMM_M(cp + 4*ldc + 8, c14, valpha, vbeta, mask);
		STORE_YMM(cp + 5*ldc, c05, valpha, vbeta); STORE_YMM_M(cp + 5*ldc + 8, c15, valpha, vbeta, mask);
	}
	for (; j + 3 < N; j += 4) {
		__m256 c00 = _mm256_setzero_ps(), c10 = _mm256_setzero_ps();
		__m256 c01 = _mm256_setzero_ps(), c11 = _mm256_setzero_ps();
		__m256 c02 = _mm256_setzero_ps(), c12 = _mm256_setzero_ps();
		__m256 c03 = _mm256_setzero_ps(), c13 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *b2 = b0 + 2 * ldb, *b3 = b0 + 3 * ldb;
		const FLOAT *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_maskload_ps(ap + 8, mask); ap += lda;
			__m256 t0 = _mm256_broadcast_ss(b0 + k), t1 = _mm256_broadcast_ss(b1 + k);
			c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
			c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
			t0 = _mm256_broadcast_ss(b2 + k); t1 = _mm256_broadcast_ss(b3 + k);
			c02 = _mm256_fmadd_ps(a0, t0, c02); c12 = _mm256_fmadd_ps(a1, t0, c12);
			c03 = _mm256_fmadd_ps(a0, t1, c03); c13 = _mm256_fmadd_ps(a1, t1, c13);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM(cp,         c00, valpha, vbeta); STORE_YMM_M(cp + 8,         c10, valpha, vbeta, mask);
		STORE_YMM(cp + ldc,   c01, valpha, vbeta); STORE_YMM_M(cp + ldc + 8,   c11, valpha, vbeta, mask);
		STORE_YMM(cp + 2*ldc, c02, valpha, vbeta); STORE_YMM_M(cp + 2*ldc + 8, c12, valpha, vbeta, mask);
		STORE_YMM(cp + 3*ldc, c03, valpha, vbeta); STORE_YMM_M(cp + 3*ldc + 8, c13, valpha, vbeta, mask);
	}
	for (; j + 2 < N; j += 3) {
		__m256 c00 = _mm256_setzero_ps(), c10 = _mm256_setzero_ps();
		__m256 c01 = _mm256_setzero_ps(), c11 = _mm256_setzero_ps();
		__m256 c02 = _mm256_setzero_ps(), c12 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *b2 = b0 + 2 * ldb;
		const FLOAT *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_maskload_ps(ap + 8, mask); ap += lda;
			__m256 t0 = _mm256_broadcast_ss(b0 + k), t1 = _mm256_broadcast_ss(b1 + k);
			c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
			c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
			t0 = _mm256_broadcast_ss(b2 + k);
			c02 = _mm256_fmadd_ps(a0, t0, c02); c12 = _mm256_fmadd_ps(a1, t0, c12);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM(cp,         c00, valpha, vbeta); STORE_YMM_M(cp + 8,         c10, valpha, vbeta, mask);
		STORE_YMM(cp + ldc,   c01, valpha, vbeta); STORE_YMM_M(cp + ldc + 8,   c11, valpha, vbeta, mask);
		STORE_YMM(cp + 2*ldc, c02, valpha, vbeta); STORE_YMM_M(cp + 2*ldc + 8, c12, valpha, vbeta, mask);
	}
	for (; j + 1 < N; j += 2) {
		__m256 c00 = _mm256_setzero_ps(), c10 = _mm256_setzero_ps();
		__m256 c01 = _mm256_setzero_ps(), c11 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m256 a0 = _mm256_loadu_ps(ap), a1 = _mm256_maskload_ps(ap + 8, mask); ap += lda;
			__m256 t0 = _mm256_broadcast_ss(b0 + k), t1 = _mm256_broadcast_ss(b1 + k);
			c00 = _mm256_fmadd_ps(a0, t0, c00); c10 = _mm256_fmadd_ps(a1, t0, c10);
			c01 = _mm256_fmadd_ps(a0, t1, c01); c11 = _mm256_fmadd_ps(a1, t1, c11);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM(cp,       c00, valpha, vbeta); STORE_YMM_M(cp + 8,       c10, valpha, vbeta, mask);
		STORE_YMM(cp + ldc, c01, valpha, vbeta); STORE_YMM_M(cp + ldc + 8, c11, valpha, vbeta, mask);
	}
	for (; j < N; ++j) {
		__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps();
		const FLOAT *ap = A, *bp = B + j * ldb;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m256 bv = _mm256_broadcast_ss(bp + k);
			c0 = _mm256_fmadd_ps(_mm256_loadu_ps(ap), bv, c0);
			c1 = _mm256_fmadd_ps(_mm256_maskload_ps(ap + 8, mask), bv, c1);
			ap += lda;
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM(cp,     c0, valpha, vbeta);
		STORE_YMM_M(cp + 8, c1, valpha, vbeta, mask);
	}
}

/* =========================================================================
 * Full 8-row strip (spill-free 8x8 + 8x4 + 8x3 + 8x2 + 8x1)
 * ========================================================================= */
static ZEN_NOINLINE ZEN_AVX2_FMA void sgemm_strip_8_zen(
	BLASLONG N, BLASLONG K, const FLOAT *A, BLASLONG lda, FLOAT alpha,
	const FLOAT *B, BLASLONG ldb,
#ifndef B0
	FLOAT beta,
#endif
	FLOAT *C, BLASLONG ldc)
{
	__m256 valpha = _mm256_set1_ps(alpha);
#ifndef B0
	__m256 vbeta = _mm256_set1_ps(beta);
#else
	__m256 vbeta = _mm256_setzero_ps();
	(void)vbeta;
#endif
	BLASLONG j = 0;

	for (; j + 7 < N; j += 8) {
		__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps();
		__m256 c2 = _mm256_setzero_ps(), c3 = _mm256_setzero_ps();
		__m256 c4 = _mm256_setzero_ps(), c5 = _mm256_setzero_ps();
		__m256 c6 = _mm256_setzero_ps(), c7 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *b2 = b0 + 2 * ldb, *b3 = b0 + 3 * ldb;
		const FLOAT *b4 = b0 + 4 * ldb, *b5 = b0 + 5 * ldb, *b6 = b0 + 6 * ldb, *b7 = b0 + 7 * ldb;
		const FLOAT *ap = A;
		BLASLONG k = 0;
		for (; k + 1 < K; k += 2) {
			__m256 a = _mm256_loadu_ps(ap); ap += lda;
			c0 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b0 + k), c0);
			c1 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b1 + k), c1);
			c2 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b2 + k), c2);
			c3 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b3 + k), c3);
			c4 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b4 + k), c4);
			c5 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b5 + k), c5);
			c6 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b6 + k), c6);
			c7 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b7 + k), c7);

			a = _mm256_loadu_ps(ap); ap += lda;
			c0 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b0 + k + 1), c0);
			c1 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b1 + k + 1), c1);
			c2 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b2 + k + 1), c2);
			c3 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b3 + k + 1), c3);
			c4 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b4 + k + 1), c4);
			c5 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b5 + k + 1), c5);
			c6 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b6 + k + 1), c6);
			c7 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b7 + k + 1), c7);
		}
		for (; k < K; ++k) {
			__m256 a = _mm256_loadu_ps(ap); ap += lda;
			c0 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b0 + k), c0);
			c1 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b1 + k), c1);
			c2 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b2 + k), c2);
			c3 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b3 + k), c3);
			c4 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b4 + k), c4);
			c5 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b5 + k), c5);
			c6 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b6 + k), c6);
			c7 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b7 + k), c7);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM(cp,         c0, valpha, vbeta); STORE_YMM(cp + ldc,   c1, valpha, vbeta);
		STORE_YMM(cp + 2*ldc, c2, valpha, vbeta); STORE_YMM(cp + 3*ldc, c3, valpha, vbeta);
		STORE_YMM(cp + 4*ldc, c4, valpha, vbeta); STORE_YMM(cp + 5*ldc, c5, valpha, vbeta);
		STORE_YMM(cp + 6*ldc, c6, valpha, vbeta); STORE_YMM(cp + 7*ldc, c7, valpha, vbeta);
	}
	for (; j + 3 < N; j += 4) {
		__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps();
		__m256 c2 = _mm256_setzero_ps(), c3 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *b2 = b0 + 2 * ldb, *b3 = b0 + 3 * ldb;
		const FLOAT *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m256 a = _mm256_loadu_ps(ap); ap += lda;
			c0 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b0 + k), c0);
			c1 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b1 + k), c1);
			c2 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b2 + k), c2);
			c3 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b3 + k), c3);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM(cp,         c0, valpha, vbeta); STORE_YMM(cp + ldc,   c1, valpha, vbeta);
		STORE_YMM(cp + 2*ldc, c2, valpha, vbeta); STORE_YMM(cp + 3*ldc, c3, valpha, vbeta);
	}
	for (; j + 2 < N; j += 3) {
		__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps(), c2 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *b2 = b0 + 2 * ldb, *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m256 a = _mm256_loadu_ps(ap); ap += lda;
			c0 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b0 + k), c0);
			c1 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b1 + k), c1);
			c2 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b2 + k), c2);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM(cp, c0, valpha, vbeta); STORE_YMM(cp + ldc, c1, valpha, vbeta); STORE_YMM(cp + 2*ldc, c2, valpha, vbeta);
	}
	for (; j + 1 < N; j += 2) {
		__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m256 a = _mm256_loadu_ps(ap); ap += lda;
			c0 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b0 + k), c0);
			c1 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b1 + k), c1);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM(cp, c0, valpha, vbeta); STORE_YMM(cp + ldc, c1, valpha, vbeta);
	}
	for (; j < N; ++j) {
		__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps();
		const FLOAT *ap = A, *bp = B + j * ldb;
		BLASLONG k = 0;
		for (; k + 1 < K; k += 2) {
			c0 = _mm256_fmadd_ps(_mm256_loadu_ps(ap), _mm256_broadcast_ss(bp + k),     c0); ap += lda;
			c1 = _mm256_fmadd_ps(_mm256_loadu_ps(ap), _mm256_broadcast_ss(bp + k + 1), c1); ap += lda;
		}
		for (; k < K; ++k) {
			c0 = _mm256_fmadd_ps(_mm256_loadu_ps(ap), _mm256_broadcast_ss(bp + k), c0); ap += lda;
		}
		STORE_YMM(C + j * ldc, _mm256_add_ps(c0, c1), valpha, vbeta);
	}
}

/* =========================================================================
 * Masked 5..7-row strip (single vectorized YMM pass over B)
 * ========================================================================= */
static ZEN_NOINLINE ZEN_AVX2_FMA void sgemm_strip_5to7_zen(
	BLASLONG rem, BLASLONG N, BLASLONG K, const FLOAT *A, BLASLONG lda, FLOAT alpha,
	const FLOAT *B, BLASLONG ldb,
#ifndef B0
	FLOAT beta,
#endif
	FLOAT *C, BLASLONG ldc)
{
	__m256i mask = _mm256_loadu_si256((const __m256i *)(sgemm_zen_mask_tbl + 8 - rem));
	__m256 valpha = _mm256_set1_ps(alpha);
#ifndef B0
	__m256 vbeta = _mm256_set1_ps(beta);
#else
	__m256 vbeta = _mm256_setzero_ps();
	(void)vbeta;
#endif
	BLASLONG j = 0;

	for (; j + 7 < N; j += 8) {
		__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps();
		__m256 c2 = _mm256_setzero_ps(), c3 = _mm256_setzero_ps();
		__m256 c4 = _mm256_setzero_ps(), c5 = _mm256_setzero_ps();
		__m256 c6 = _mm256_setzero_ps(), c7 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *b2 = b0 + 2 * ldb, *b3 = b0 + 3 * ldb;
		const FLOAT *b4 = b0 + 4 * ldb, *b5 = b0 + 5 * ldb, *b6 = b0 + 6 * ldb, *b7 = b0 + 7 * ldb;
		const FLOAT *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m256 a = _mm256_maskload_ps(ap, mask); ap += lda;
			c0 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b0 + k), c0);
			c1 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b1 + k), c1);
			c2 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b2 + k), c2);
			c3 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b3 + k), c3);
			c4 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b4 + k), c4);
			c5 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b5 + k), c5);
			c6 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b6 + k), c6);
			c7 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b7 + k), c7);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM_M(cp,         c0, valpha, vbeta, mask); STORE_YMM_M(cp + ldc,   c1, valpha, vbeta, mask);
		STORE_YMM_M(cp + 2*ldc, c2, valpha, vbeta, mask); STORE_YMM_M(cp + 3*ldc, c3, valpha, vbeta, mask);
		STORE_YMM_M(cp + 4*ldc, c4, valpha, vbeta, mask); STORE_YMM_M(cp + 5*ldc, c5, valpha, vbeta, mask);
		STORE_YMM_M(cp + 6*ldc, c6, valpha, vbeta, mask); STORE_YMM_M(cp + 7*ldc, c7, valpha, vbeta, mask);
	}
	for (; j + 3 < N; j += 4) {
		__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps();
		__m256 c2 = _mm256_setzero_ps(), c3 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *b2 = b0 + 2 * ldb, *b3 = b0 + 3 * ldb;
		const FLOAT *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m256 a = _mm256_maskload_ps(ap, mask); ap += lda;
			c0 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b0 + k), c0);
			c1 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b1 + k), c1);
			c2 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b2 + k), c2);
			c3 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b3 + k), c3);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM_M(cp,         c0, valpha, vbeta, mask); STORE_YMM_M(cp + ldc,   c1, valpha, vbeta, mask);
		STORE_YMM_M(cp + 2*ldc, c2, valpha, vbeta, mask); STORE_YMM_M(cp + 3*ldc, c3, valpha, vbeta, mask);
	}
	for (; j + 2 < N; j += 3) {
		__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps(), c2 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *b2 = b0 + 2 * ldb, *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m256 a = _mm256_maskload_ps(ap, mask); ap += lda;
			c0 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b0 + k), c0);
			c1 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b1 + k), c1);
			c2 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b2 + k), c2);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM_M(cp, c0, valpha, vbeta, mask); STORE_YMM_M(cp + ldc, c1, valpha, vbeta, mask); STORE_YMM_M(cp + 2*ldc, c2, valpha, vbeta, mask);
	}
	for (; j + 1 < N; j += 2) {
		__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m256 a = _mm256_maskload_ps(ap, mask); ap += lda;
			c0 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b0 + k), c0);
			c1 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b1 + k), c1);
		}
		FLOAT *cp = C + j * ldc;
		STORE_YMM_M(cp, c0, valpha, vbeta, mask); STORE_YMM_M(cp + ldc, c1, valpha, vbeta, mask);
	}
	for (; j < N; ++j) {
		__m256 c0 = _mm256_setzero_ps();
		const FLOAT *ap = A, *bp = B + j * ldb;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			c0 = _mm256_fmadd_ps(_mm256_maskload_ps(ap, mask), _mm256_broadcast_ss(bp + k), c0);
			ap += lda;
		}
		STORE_YMM_M(C + j * ldc, c0, valpha, vbeta, mask);
	}
}

/* =========================================================================
 * 1..4-row strip (128-bit XMM, unmasked for rem==4, masked for rem==1..3)
 * ========================================================================= */
static ZEN_NOINLINE ZEN_AVX2_FMA void sgemm_strip_1to4_zen(
	BLASLONG rem, BLASLONG N, BLASLONG K, const FLOAT *A, BLASLONG lda, FLOAT alpha,
	const FLOAT *B, BLASLONG ldb,
#ifndef B0
	FLOAT beta,
#endif
	FLOAT *C, BLASLONG ldc)
{
	__m128 valpha128 = _mm_set1_ps(alpha);
#ifndef B0
	__m128 vbeta128 = _mm_set1_ps(beta);
#else
	__m128 vbeta128 = _mm_setzero_ps();
	(void)vbeta128;
#endif
	__m128i mask = _mm_loadu_si128((const __m128i *)(sgemm_zen_mask_tbl + 8 - rem));
	BLASLONG j = 0;

	for (; j + 7 < N; j += 8) {
		__m128 c0 = _mm_setzero_ps(), c1 = _mm_setzero_ps();
		__m128 c2 = _mm_setzero_ps(), c3 = _mm_setzero_ps();
		__m128 c4 = _mm_setzero_ps(), c5 = _mm_setzero_ps();
		__m128 c6 = _mm_setzero_ps(), c7 = _mm_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *b2 = b0 + 2 * ldb, *b3 = b0 + 3 * ldb;
		const FLOAT *b4 = b0 + 4 * ldb, *b5 = b0 + 5 * ldb, *b6 = b0 + 6 * ldb, *b7 = b0 + 7 * ldb;
		const FLOAT *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m128 av = (rem == 4) ? _mm_loadu_ps(ap) : _mm_maskload_ps(ap, mask); ap += lda;
			c0 = _mm_fmadd_ps(av, _mm_broadcast_ss(b0 + k), c0);
			c1 = _mm_fmadd_ps(av, _mm_broadcast_ss(b1 + k), c1);
			c2 = _mm_fmadd_ps(av, _mm_broadcast_ss(b2 + k), c2);
			c3 = _mm_fmadd_ps(av, _mm_broadcast_ss(b3 + k), c3);
			c4 = _mm_fmadd_ps(av, _mm_broadcast_ss(b4 + k), c4);
			c5 = _mm_fmadd_ps(av, _mm_broadcast_ss(b5 + k), c5);
			c6 = _mm_fmadd_ps(av, _mm_broadcast_ss(b6 + k), c6);
			c7 = _mm_fmadd_ps(av, _mm_broadcast_ss(b7 + k), c7);
		}
		FLOAT *cp = C + j * ldc;
		if (rem == 4) {
			STORE_XMM(cp,         c0, valpha128, vbeta128); STORE_XMM(cp + ldc,   c1, valpha128, vbeta128);
			STORE_XMM(cp + 2*ldc, c2, valpha128, vbeta128); STORE_XMM(cp + 3*ldc, c3, valpha128, vbeta128);
			STORE_XMM(cp + 4*ldc, c4, valpha128, vbeta128); STORE_XMM(cp + 5*ldc, c5, valpha128, vbeta128);
			STORE_XMM(cp + 6*ldc, c6, valpha128, vbeta128); STORE_XMM(cp + 7*ldc, c7, valpha128, vbeta128);
		} else {
			STORE_XMM_M(cp,         c0, valpha128, vbeta128, mask); STORE_XMM_M(cp + ldc,   c1, valpha128, vbeta128, mask);
			STORE_XMM_M(cp + 2*ldc, c2, valpha128, vbeta128, mask); STORE_XMM_M(cp + 3*ldc, c3, valpha128, vbeta128, mask);
			STORE_XMM_M(cp + 4*ldc, c4, valpha128, vbeta128, mask); STORE_XMM_M(cp + 5*ldc, c5, valpha128, vbeta128, mask);
			STORE_XMM_M(cp + 6*ldc, c6, valpha128, vbeta128, mask); STORE_XMM_M(cp + 7*ldc, c7, valpha128, vbeta128, mask);
		}
	}
	for (; j + 3 < N; j += 4) {
		__m128 c0 = _mm_setzero_ps(), c1 = _mm_setzero_ps();
		__m128 c2 = _mm_setzero_ps(), c3 = _mm_setzero_ps();
		const FLOAT *b0 = B + j * ldb, *b1 = b0 + ldb, *b2 = b0 + 2 * ldb, *b3 = b0 + 3 * ldb;
		const FLOAT *ap = A;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m128 av = (rem == 4) ? _mm_loadu_ps(ap) : _mm_maskload_ps(ap, mask); ap += lda;
			c0 = _mm_fmadd_ps(av, _mm_broadcast_ss(b0 + k), c0);
			c1 = _mm_fmadd_ps(av, _mm_broadcast_ss(b1 + k), c1);
			c2 = _mm_fmadd_ps(av, _mm_broadcast_ss(b2 + k), c2);
			c3 = _mm_fmadd_ps(av, _mm_broadcast_ss(b3 + k), c3);
		}
		FLOAT *cp = C + j * ldc;
		if (rem == 4) {
			STORE_XMM(cp,         c0, valpha128, vbeta128); STORE_XMM(cp + ldc,   c1, valpha128, vbeta128);
			STORE_XMM(cp + 2*ldc, c2, valpha128, vbeta128); STORE_XMM(cp + 3*ldc, c3, valpha128, vbeta128);
		} else {
			STORE_XMM_M(cp,         c0, valpha128, vbeta128, mask); STORE_XMM_M(cp + ldc,   c1, valpha128, vbeta128, mask);
			STORE_XMM_M(cp + 2*ldc, c2, valpha128, vbeta128, mask); STORE_XMM_M(cp + 3*ldc, c3, valpha128, vbeta128, mask);
		}
	}
	for (; j < N; ++j) {
		__m128 c0 = _mm_setzero_ps();
		const FLOAT *ap = A, *bp = B + j * ldb;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m128 av = (rem == 4) ? _mm_loadu_ps(ap) : _mm_maskload_ps(ap, mask); ap += lda;
			c0 = _mm_fmadd_ps(av, _mm_broadcast_ss(bp + k), c0);
		}
		if (rem == 4) {
			STORE_XMM(C + j * ldc, c0, valpha128, vbeta128);
		} else {
			STORE_XMM_M(C + j * ldc, c0, valpha128, vbeta128, mask);
		}
	}
}

/* =========================================================================
 * Entry point: tiny prologue + fast path for M==4, N==4; delegates larger
 * strips to noinline helpers so small N=4..8 never pay prologue overhead.
 * ========================================================================= */
#ifdef B0
ZEN_AVX2_FMA int CNAME(BLASLONG M, BLASLONG N, BLASLONG K, IFLOAT *A, BLASLONG lda, FLOAT alpha, IFLOAT *B, BLASLONG ldb, FLOAT *C, BLASLONG ldc)
#else
ZEN_AVX2_FMA int CNAME(BLASLONG M, BLASLONG N, BLASLONG K, IFLOAT *A, BLASLONG lda, FLOAT alpha, IFLOAT *B, BLASLONG ldb, FLOAT beta, FLOAT *C, BLASLONG ldc)
#endif
{
	/* Ultra-light inline fast path for 4x4 (no register spills / tiny prologue) */
	if (M == 4 && N == 4) {
		__m128 c0 = _mm_setzero_ps(), c1 = _mm_setzero_ps();
		__m128 c2 = _mm_setzero_ps(), c3 = _mm_setzero_ps();
		const FLOAT *ap = A;
		const FLOAT *b0 = B, *b1 = B + ldb, *b2 = B + 2 * ldb, *b3 = B + 3 * ldb;
		BLASLONG k;
		for (k = 0; k < K; ++k) {
			__m128 av = _mm_loadu_ps(ap); ap += lda;
			c0 = _mm_fmadd_ps(av, _mm_broadcast_ss(b0 + k), c0);
			c1 = _mm_fmadd_ps(av, _mm_broadcast_ss(b1 + k), c1);
			c2 = _mm_fmadd_ps(av, _mm_broadcast_ss(b2 + k), c2);
			c3 = _mm_fmadd_ps(av, _mm_broadcast_ss(b3 + k), c3);
		}
		__m128 valpha128 = _mm_set1_ps(alpha);
#ifndef B0
		__m128 vbeta128 = _mm_set1_ps(beta);
#else
		__m128 vbeta128 = _mm_setzero_ps();
		(void)vbeta128;
#endif
		STORE_XMM(C,         c0, valpha128, vbeta128);
		STORE_XMM(C + ldc,   c1, valpha128, vbeta128);
		STORE_XMM(C + 2*ldc, c2, valpha128, vbeta128);
		STORE_XMM(C + 3*ldc, c3, valpha128, vbeta128);
		return 0;
	}

	BLASLONG i = 0;
	for (; i + 15 < M; i += 16) {
#ifdef B0
		sgemm_strip_16_zen(N, K, A + i, lda, alpha, B, ldb, C + i, ldc);
#else
		sgemm_strip_16_zen(N, K, A + i, lda, alpha, B, ldb, beta, C + i, ldc);
#endif
	}

	BLASLONG rem = M - i;
	if (rem >= 9) {
#ifdef B0
		sgemm_strip_9to15_zen(rem, N, K, A + i, lda, alpha, B, ldb, C + i, ldc);
#else
		sgemm_strip_9to15_zen(rem, N, K, A + i, lda, alpha, B, ldb, beta, C + i, ldc);
#endif
	} else if (rem == 8) {
#ifdef B0
		sgemm_strip_8_zen(N, K, A + i, lda, alpha, B, ldb, C + i, ldc);
#else
		sgemm_strip_8_zen(N, K, A + i, lda, alpha, B, ldb, beta, C + i, ldc);
#endif
	} else if (rem >= 5) {
#ifdef B0
		sgemm_strip_5to7_zen(rem, N, K, A + i, lda, alpha, B, ldb, C + i, ldc);
#else
		sgemm_strip_5to7_zen(rem, N, K, A + i, lda, alpha, B, ldb, beta, C + i, ldc);
#endif
	} else if (rem >= 1) {
#ifdef B0
		sgemm_strip_1to4_zen(rem, N, K, A + i, lda, alpha, B, ldb, C + i, ldc);
#else
		sgemm_strip_1to4_zen(rem, N, K, A + i, lda, alpha, B, ldb, beta, C + i, ldc);
#endif
	}

	return 0;
}

#else
#include "../generic/gemm_small_matrix_kernel_nn.c"
#endif
