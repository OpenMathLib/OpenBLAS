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

/* AVX2+FMA small-matrix NN SGEMM kernel tuned for AMD Zen (Zen 2/3/4).
 * Uses 16x4 and 8x8 register-blocked microkernels with 4-way K-unrolled
 * vbroadcastf128 + vpermilps B-column broadcasts (4x fewer B memory loads
 * along the unit-stride K dimension) adapted from AutoPrize Zen 3 kernels
 * (https://github.com/rohanarun/autoprize-gemm).
 */

#if defined(__AVX2__) && \
    ((defined(__GNUC__) && !defined(__clang__) && __GNUC__ >= 6) || \
     (defined(__clang__) && __clang_major__ >= 9) || \
     defined(_MSC_VER))

#include "common.h"
#include <immintrin.h>

#if defined(__GNUC__) || defined(__clang__)
#define ZEN_AVX2_FMA __attribute__((target("avx2,fma")))
#else
#define ZEN_AVX2_FMA
#endif

#ifdef B0
#define STORE_YMM(cptr, acc, valpha, vbeta) \
	_mm256_storeu_ps((cptr), _mm256_mul_ps((acc), (valpha)))
#define STORE_XMM(cptr, acc, valpha, vbeta) \
	_mm_storeu_ps((cptr), _mm_mul_ps((acc), (valpha)))
#define STORE_SCALAR(cptr, acc, alpha, beta) \
	(*(cptr) = (alpha) * (acc))
#else
#define STORE_YMM(cptr, acc, valpha, vbeta) \
	_mm256_storeu_ps((cptr), _mm256_fmadd_ps((valpha), (acc), _mm256_mul_ps((vbeta), _mm256_loadu_ps((cptr)))))
#define STORE_XMM(cptr, acc, valpha, vbeta) \
	_mm_storeu_ps((cptr), _mm_fmadd_ps((valpha), (acc), _mm_mul_ps((vbeta), _mm_loadu_ps((cptr)))))
#define STORE_SCALAR(cptr, acc, alpha, beta) \
	(*(cptr) = (beta) * (*(cptr)) + (alpha) * (acc))
#endif

/* 16x4 column-major microkernel:
 *   A: 16 x K (col-major, stride lda)
 *   B:  K x 4 (col-major, stride ldb)
 *   C: 16 x 4 (col-major, stride ldc)
 * 8 YMM accumulators (c00..c13), 4-way K unroll using vbroadcastf128 + vpermilps.
 */
static inline ZEN_AVX2_FMA void sgemm_small_16x4_zen(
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

	const FLOAT *b0 = B;
	const FLOAT *b1 = B + ldb;
	const FLOAT *b2 = B + 2 * ldb;
	const FLOAT *b3 = B + 3 * ldb;
	const FLOAT *ap = A;

	BLASLONG k = 0;
	for (; k + 3 < K; k += 4) {
		__m256 bv0 = _mm256_broadcast_ps((const __m128 *)(b0 + k));
		__m256 bv1 = _mm256_broadcast_ps((const __m128 *)(b1 + k));
		__m256 bv2 = _mm256_broadcast_ps((const __m128 *)(b2 + k));
		__m256 bv3 = _mm256_broadcast_ps((const __m128 *)(b3 + k));

		/* k + 0 */
		__m256 a0 = _mm256_loadu_ps(ap);
		__m256 a1 = _mm256_loadu_ps(ap + 8);
		ap += lda;
		__m256 t0 = _mm256_permute_ps(bv0, 0x00);
		__m256 t1 = _mm256_permute_ps(bv1, 0x00);
		c00 = _mm256_fmadd_ps(a0, t0, c00);
		c10 = _mm256_fmadd_ps(a1, t0, c10);
		c01 = _mm256_fmadd_ps(a0, t1, c01);
		c11 = _mm256_fmadd_ps(a1, t1, c11);
		t0 = _mm256_permute_ps(bv2, 0x00);
		t1 = _mm256_permute_ps(bv3, 0x00);
		c02 = _mm256_fmadd_ps(a0, t0, c02);
		c12 = _mm256_fmadd_ps(a1, t0, c12);
		c03 = _mm256_fmadd_ps(a0, t1, c03);
		c13 = _mm256_fmadd_ps(a1, t1, c13);

		/* k + 1 */
		a0 = _mm256_loadu_ps(ap);
		a1 = _mm256_loadu_ps(ap + 8);
		ap += lda;
		t0 = _mm256_permute_ps(bv0, 0x55);
		t1 = _mm256_permute_ps(bv1, 0x55);
		c00 = _mm256_fmadd_ps(a0, t0, c00);
		c10 = _mm256_fmadd_ps(a1, t0, c10);
		c01 = _mm256_fmadd_ps(a0, t1, c01);
		c11 = _mm256_fmadd_ps(a1, t1, c11);
		t0 = _mm256_permute_ps(bv2, 0x55);
		t1 = _mm256_permute_ps(bv3, 0x55);
		c02 = _mm256_fmadd_ps(a0, t0, c02);
		c12 = _mm256_fmadd_ps(a1, t0, c12);
		c03 = _mm256_fmadd_ps(a0, t1, c03);
		c13 = _mm256_fmadd_ps(a1, t1, c13);

		/* k + 2 */
		a0 = _mm256_loadu_ps(ap);
		a1 = _mm256_loadu_ps(ap + 8);
		ap += lda;
		t0 = _mm256_permute_ps(bv0, 0xAA);
		t1 = _mm256_permute_ps(bv1, 0xAA);
		c00 = _mm256_fmadd_ps(a0, t0, c00);
		c10 = _mm256_fmadd_ps(a1, t0, c10);
		c01 = _mm256_fmadd_ps(a0, t1, c01);
		c11 = _mm256_fmadd_ps(a1, t1, c11);
		t0 = _mm256_permute_ps(bv2, 0xAA);
		t1 = _mm256_permute_ps(bv3, 0xAA);
		c02 = _mm256_fmadd_ps(a0, t0, c02);
		c12 = _mm256_fmadd_ps(a1, t0, c12);
		c03 = _mm256_fmadd_ps(a0, t1, c03);
		c13 = _mm256_fmadd_ps(a1, t1, c13);

		/* k + 3 */
		a0 = _mm256_loadu_ps(ap);
		a1 = _mm256_loadu_ps(ap + 8);
		ap += lda;
		t0 = _mm256_permute_ps(bv0, 0xFF);
		t1 = _mm256_permute_ps(bv1, 0xFF);
		c00 = _mm256_fmadd_ps(a0, t0, c00);
		c10 = _mm256_fmadd_ps(a1, t0, c10);
		c01 = _mm256_fmadd_ps(a0, t1, c01);
		c11 = _mm256_fmadd_ps(a1, t1, c11);
		t0 = _mm256_permute_ps(bv2, 0xFF);
		t1 = _mm256_permute_ps(bv3, 0xFF);
		c02 = _mm256_fmadd_ps(a0, t0, c02);
		c12 = _mm256_fmadd_ps(a1, t0, c12);
		c03 = _mm256_fmadd_ps(a0, t1, c03);
		c13 = _mm256_fmadd_ps(a1, t1, c13);
	}
	for (; k < K; ++k) {
		__m256 a0 = _mm256_loadu_ps(ap);
		__m256 a1 = _mm256_loadu_ps(ap + 8);
		ap += lda;
		__m256 t0 = _mm256_broadcast_ss(b0 + k);
		__m256 t1 = _mm256_broadcast_ss(b1 + k);
		c00 = _mm256_fmadd_ps(a0, t0, c00);
		c10 = _mm256_fmadd_ps(a1, t0, c10);
		c01 = _mm256_fmadd_ps(a0, t1, c01);
		c11 = _mm256_fmadd_ps(a1, t1, c11);
		t0 = _mm256_broadcast_ss(b2 + k);
		t1 = _mm256_broadcast_ss(b3 + k);
		c02 = _mm256_fmadd_ps(a0, t0, c02);
		c12 = _mm256_fmadd_ps(a1, t0, c12);
		c03 = _mm256_fmadd_ps(a0, t1, c03);
		c13 = _mm256_fmadd_ps(a1, t1, c13);
	}

	__m256 valpha = _mm256_set1_ps(alpha);
#ifndef B0
	__m256 vbeta = _mm256_set1_ps(beta);
#else
	__m256 vbeta = _mm256_setzero_ps();
	(void)vbeta;
#endif
	STORE_YMM(C,             c00, valpha, vbeta);
	STORE_YMM(C + 8,         c10, valpha, vbeta);
	STORE_YMM(C + ldc,       c01, valpha, vbeta);
	STORE_YMM(C + ldc + 8,   c11, valpha, vbeta);
	STORE_YMM(C + 2*ldc,     c02, valpha, vbeta);
	STORE_YMM(C + 2*ldc + 8, c12, valpha, vbeta);
	STORE_YMM(C + 3*ldc,     c03, valpha, vbeta);
	STORE_YMM(C + 3*ldc + 8, c13, valpha, vbeta);
}

/* 8x8 column-major microkernel:
 *   A: 8 x K (col-major, stride lda)
 *   B: K x 8 (col-major, stride ldb)
 *   C: 8 x 8 (col-major, stride ldc)
 * 8 YMM accumulators (c0..c7), 4-way K unroll using vbroadcastf128 + vpermilps.
 */
static inline ZEN_AVX2_FMA void sgemm_small_8x8_zen(
	BLASLONG K, const FLOAT *A, BLASLONG lda, FLOAT alpha,
	const FLOAT *B, BLASLONG ldb,
#ifndef B0
	FLOAT beta,
#endif
	FLOAT *C, BLASLONG ldc)
{
	__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps();
	__m256 c2 = _mm256_setzero_ps(), c3 = _mm256_setzero_ps();
	__m256 c4 = _mm256_setzero_ps(), c5 = _mm256_setzero_ps();
	__m256 c6 = _mm256_setzero_ps(), c7 = _mm256_setzero_ps();

	const FLOAT *b0 = B;
	const FLOAT *b1 = B + ldb;
	const FLOAT *b2 = B + 2 * ldb;
	const FLOAT *b3 = B + 3 * ldb;
	const FLOAT *b4 = B + 4 * ldb;
	const FLOAT *b5 = B + 5 * ldb;
	const FLOAT *b6 = B + 6 * ldb;
	const FLOAT *b7 = B + 7 * ldb;
	const FLOAT *ap = A;

	BLASLONG k = 0;
	for (; k + 3 < K; k += 4) {
		__m256 bv0 = _mm256_broadcast_ps((const __m128 *)(b0 + k));
		__m256 bv1 = _mm256_broadcast_ps((const __m128 *)(b1 + k));
		__m256 bv2 = _mm256_broadcast_ps((const __m128 *)(b2 + k));
		__m256 bv3 = _mm256_broadcast_ps((const __m128 *)(b3 + k));
		__m256 bv4 = _mm256_broadcast_ps((const __m128 *)(b4 + k));
		__m256 bv5 = _mm256_broadcast_ps((const __m128 *)(b5 + k));
		__m256 bv6 = _mm256_broadcast_ps((const __m128 *)(b6 + k));
		__m256 bv7 = _mm256_broadcast_ps((const __m128 *)(b7 + k));

		__m256 a = _mm256_loadu_ps(ap); ap += lda;
		c0 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv0, 0x00), c0);
		c1 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv1, 0x00), c1);
		c2 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv2, 0x00), c2);
		c3 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv3, 0x00), c3);
		c4 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv4, 0x00), c4);
		c5 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv5, 0x00), c5);
		c6 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv6, 0x00), c6);
		c7 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv7, 0x00), c7);

		a = _mm256_loadu_ps(ap); ap += lda;
		c0 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv0, 0x55), c0);
		c1 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv1, 0x55), c1);
		c2 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv2, 0x55), c2);
		c3 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv3, 0x55), c3);
		c4 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv4, 0x55), c4);
		c5 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv5, 0x55), c5);
		c6 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv6, 0x55), c6);
		c7 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv7, 0x55), c7);

		a = _mm256_loadu_ps(ap); ap += lda;
		c0 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv0, 0xAA), c0);
		c1 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv1, 0xAA), c1);
		c2 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv2, 0xAA), c2);
		c3 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv3, 0xAA), c3);
		c4 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv4, 0xAA), c4);
		c5 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv5, 0xAA), c5);
		c6 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv6, 0xAA), c6);
		c7 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv7, 0xAA), c7);

		a = _mm256_loadu_ps(ap); ap += lda;
		c0 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv0, 0xFF), c0);
		c1 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv1, 0xFF), c1);
		c2 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv2, 0xFF), c2);
		c3 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv3, 0xFF), c3);
		c4 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv4, 0xFF), c4);
		c5 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv5, 0xFF), c5);
		c6 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv6, 0xFF), c6);
		c7 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv7, 0xFF), c7);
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

	__m256 valpha = _mm256_set1_ps(alpha);
#ifndef B0
	__m256 vbeta = _mm256_set1_ps(beta);
#else
	__m256 vbeta = _mm256_setzero_ps();
	(void)vbeta;
#endif
	STORE_YMM(C,         c0, valpha, vbeta);
	STORE_YMM(C + ldc,   c1, valpha, vbeta);
	STORE_YMM(C + 2*ldc, c2, valpha, vbeta);
	STORE_YMM(C + 3*ldc, c3, valpha, vbeta);
	STORE_YMM(C + 4*ldc, c4, valpha, vbeta);
	STORE_YMM(C + 5*ldc, c5, valpha, vbeta);
	STORE_YMM(C + 6*ldc, c6, valpha, vbeta);
	STORE_YMM(C + 7*ldc, c7, valpha, vbeta);
}

/* 8x4 column-major microkernel */
static inline ZEN_AVX2_FMA void sgemm_small_8x4_zen(
	BLASLONG K, const FLOAT *A, BLASLONG lda, FLOAT alpha,
	const FLOAT *B, BLASLONG ldb,
#ifndef B0
	FLOAT beta,
#endif
	FLOAT *C, BLASLONG ldc)
{
	__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps();
	__m256 c2 = _mm256_setzero_ps(), c3 = _mm256_setzero_ps();
	const FLOAT *b0 = B, *b1 = B + ldb, *b2 = B + 2 * ldb, *b3 = B + 3 * ldb;
	const FLOAT *ap = A;

	BLASLONG k = 0;
	for (; k + 3 < K; k += 4) {
		__m256 bv0 = _mm256_broadcast_ps((const __m128 *)(b0 + k));
		__m256 bv1 = _mm256_broadcast_ps((const __m128 *)(b1 + k));
		__m256 bv2 = _mm256_broadcast_ps((const __m128 *)(b2 + k));
		__m256 bv3 = _mm256_broadcast_ps((const __m128 *)(b3 + k));

		__m256 a = _mm256_loadu_ps(ap); ap += lda;
		c0 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv0, 0x00), c0);
		c1 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv1, 0x00), c1);
		c2 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv2, 0x00), c2);
		c3 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv3, 0x00), c3);

		a = _mm256_loadu_ps(ap); ap += lda;
		c0 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv0, 0x55), c0);
		c1 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv1, 0x55), c1);
		c2 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv2, 0x55), c2);
		c3 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv3, 0x55), c3);

		a = _mm256_loadu_ps(ap); ap += lda;
		c0 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv0, 0xAA), c0);
		c1 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv1, 0xAA), c1);
		c2 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv2, 0xAA), c2);
		c3 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv3, 0xAA), c3);

		a = _mm256_loadu_ps(ap); ap += lda;
		c0 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv0, 0xFF), c0);
		c1 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv1, 0xFF), c1);
		c2 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv2, 0xFF), c2);
		c3 = _mm256_fmadd_ps(a, _mm256_permute_ps(bv3, 0xFF), c3);
	}
	for (; k < K; ++k) {
		__m256 a = _mm256_loadu_ps(ap); ap += lda;
		c0 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b0 + k), c0);
		c1 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b1 + k), c1);
		c2 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b2 + k), c2);
		c3 = _mm256_fmadd_ps(a, _mm256_broadcast_ss(b3 + k), c3);
	}

	__m256 valpha = _mm256_set1_ps(alpha);
#ifndef B0
	__m256 vbeta = _mm256_set1_ps(beta);
#else
	__m256 vbeta = _mm256_setzero_ps();
	(void)vbeta;
#endif
	STORE_YMM(C,         c0, valpha, vbeta);
	STORE_YMM(C + ldc,   c1, valpha, vbeta);
	STORE_YMM(C + 2*ldc, c2, valpha, vbeta);
	STORE_YMM(C + 3*ldc, c3, valpha, vbeta);
}

#ifdef B0
ZEN_AVX2_FMA int CNAME(BLASLONG M, BLASLONG N, BLASLONG K, IFLOAT *A, BLASLONG lda, FLOAT alpha, IFLOAT *B, BLASLONG ldb, FLOAT *C, BLASLONG ldc)
#else
ZEN_AVX2_FMA int CNAME(BLASLONG M, BLASLONG N, BLASLONG K, IFLOAT *A, BLASLONG lda, FLOAT alpha, IFLOAT *B, BLASLONG ldb, FLOAT beta, FLOAT *C, BLASLONG ldc)
#endif
{
	__m256 valpha = _mm256_set1_ps(alpha);
	__m128 valpha128 = _mm_set1_ps(alpha);
#ifndef B0
	__m256 vbeta = _mm256_set1_ps(beta);
	__m128 vbeta128 = _mm_set1_ps(beta);
#else
	__m256 vbeta = _mm256_setzero_ps();
	__m128 vbeta128 = _mm_setzero_ps();
	(void)vbeta;
	(void)vbeta128;
#endif

	BLASLONG i = 0;

	/* 16-row strips: 16x4 tiles + 16x1 tail */
	for (; i + 15 < M; i += 16) {
		BLASLONG j = 0;
		for (; j + 3 < N; j += 4) {
#ifdef B0
			sgemm_small_16x4_zen(K, A + i, lda, alpha, B + j * ldb, ldb, C + i + j * ldc, ldc);
#else
			sgemm_small_16x4_zen(K, A + i, lda, alpha, B + j * ldb, ldb, beta, C + i + j * ldc, ldc);
#endif
		}
		for (; j < N; ++j) {
			__m256 c0 = _mm256_setzero_ps(), c1 = _mm256_setzero_ps();
			const FLOAT *ap = A + i;
			const FLOAT *bp = B + j * ldb;
			BLASLONG k;
			for (k = 0; k < K; ++k) {
				__m256 bv = _mm256_broadcast_ss(bp + k);
				c0 = _mm256_fmadd_ps(_mm256_loadu_ps(ap),     bv, c0);
				c1 = _mm256_fmadd_ps(_mm256_loadu_ps(ap + 8), bv, c1);
				ap += lda;
			}
			STORE_YMM(C + i + j * ldc,     c0, valpha, vbeta);
			STORE_YMM(C + i + 8 + j * ldc, c1, valpha, vbeta);
		}
	}

	/* 8-row strip: 8x8 tiles + 8x4 tile + 8x1 tail */
	for (; i + 7 < M; i += 8) {
		BLASLONG j = 0;
		for (; j + 7 < N; j += 8) {
#ifdef B0
			sgemm_small_8x8_zen(K, A + i, lda, alpha, B + j * ldb, ldb, C + i + j * ldc, ldc);
#else
			sgemm_small_8x8_zen(K, A + i, lda, alpha, B + j * ldb, ldb, beta, C + i + j * ldc, ldc);
#endif
		}
		for (; j + 3 < N; j += 4) {
#ifdef B0
			sgemm_small_8x4_zen(K, A + i, lda, alpha, B + j * ldb, ldb, C + i + j * ldc, ldc);
#else
			sgemm_small_8x4_zen(K, A + i, lda, alpha, B + j * ldb, ldb, beta, C + i + j * ldc, ldc);
#endif
		}
		for (; j < N; ++j) {
			__m256 c0 = _mm256_setzero_ps();
			const FLOAT *ap = A + i;
			const FLOAT *bp = B + j * ldb;
			BLASLONG k;
			for (k = 0; k < K; ++k) {
				c0 = _mm256_fmadd_ps(_mm256_loadu_ps(ap), _mm256_broadcast_ss(bp + k), c0);
				ap += lda;
			}
			STORE_YMM(C + i + j * ldc, c0, valpha, vbeta);
		}
	}

	/* 4-row strip (SSE 128-bit): 4x4 + 4x1 */
	for (; i + 3 < M; i += 4) {
		BLASLONG j = 0;
		for (; j + 3 < N; j += 4) {
			__m128 c0 = _mm_setzero_ps(), c1 = _mm_setzero_ps();
			__m128 c2 = _mm_setzero_ps(), c3 = _mm_setzero_ps();
			const FLOAT *ap = A + i;
			const FLOAT *b0 = B + j * ldb;
			const FLOAT *b1 = b0 + ldb, *b2 = b0 + 2 * ldb, *b3 = b0 + 3 * ldb;
			BLASLONG k;
			for (k = 0; k < K; ++k) {
				__m128 av = _mm_loadu_ps(ap); ap += lda;
				c0 = _mm_fmadd_ps(av, _mm_broadcast_ss(b0 + k), c0);
				c1 = _mm_fmadd_ps(av, _mm_broadcast_ss(b1 + k), c1);
				c2 = _mm_fmadd_ps(av, _mm_broadcast_ss(b2 + k), c2);
				c3 = _mm_fmadd_ps(av, _mm_broadcast_ss(b3 + k), c3);
			}
			STORE_XMM(C + i + j * ldc,       c0, valpha128, vbeta128);
			STORE_XMM(C + i + (j+1) * ldc,   c1, valpha128, vbeta128);
			STORE_XMM(C + i + (j+2) * ldc,   c2, valpha128, vbeta128);
			STORE_XMM(C + i + (j+3) * ldc,   c3, valpha128, vbeta128);
		}
		for (; j < N; ++j) {
			__m128 c0 = _mm_setzero_ps();
			const FLOAT *ap = A + i;
			const FLOAT *bp = B + j * ldb;
			BLASLONG k;
			for (k = 0; k < K; ++k) {
				c0 = _mm_fmadd_ps(_mm_loadu_ps(ap), _mm_broadcast_ss(bp + k), c0);
				ap += lda;
			}
			STORE_XMM(C + i + j * ldc, c0, valpha128, vbeta128);
		}
	}

	/* Scalar M tail (1..3 rows) */
	for (; i < M; ++i) {
		BLASLONG j;
		for (j = 0; j < N; ++j) {
			FLOAT acc = 0.0f;
			const FLOAT *bp = B + j * ldb;
			BLASLONG k;
			for (k = 0; k < K; ++k) {
				acc += A[i + k * lda] * bp[k];
			}
			STORE_SCALAR(C + i + j * ldc, acc, alpha, beta);
		}
	}

	return 0;
}

#else
#include "../generic/gemm_small_matrix_kernel_nn.c"
#endif
