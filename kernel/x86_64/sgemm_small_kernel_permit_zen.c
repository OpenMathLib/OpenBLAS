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

#include "common.h"

int CNAME(int transa, int transb, BLASLONG M, BLASLONG N, BLASLONG K, FLOAT alpha, FLOAT beta)
{
	(void)alpha;
#if defined(__AVX2__) && \
    ((defined(__GNUC__) && !defined(__clang__) && __GNUC__ >= 6) || \
     (defined(__clang__) && __clang_major__ >= 9) || \
     defined(_MSC_VER))
	/* NT/TN/TT (and RowMajor with a transpose, via the argument swap in
	 * interface/gemm.c): sgemm_small_kernel_template_zen.c.
	 * ZEN: same size caps as NN. beta == 1 with K < 8 and
	 * M >= 32 is mostly the C update; there the small kernel measured down
	 * to 0.6x of the packed path (which skips its beta pass for beta == 1)
	 * on Zen 4. Above 64^3 interface/gemm.c may use more than one thread
	 * (default GEMM_MULTITHREAD_THRESHOLD). */
	if (transa != 0 || transb != 0) {
#if defined(ZEN)
		if (M > 128 || N > 128 || K > 256)
			return 0;
		if (beta == ONE && K < 8 && M >= 32)
			return 0;
		return (double)M * (double)N * (double)K <= 64.0 * 64.0 * 64.0;
#else
		/* HASWELL, measured on Raptor Lake (i5-14600K) */
		if (M > 128 || N > 128 || K > 256)
			return 0;
		/* mostly the C update, as on ZEN */
		if (beta != ZERO && K < 8 && M >= 32)
			return 0;
		if (transa != 0) {
			/* TN/TT copy A into a small buffer. That does not pay off for
			 * very short K with a tall C, nor (on the E-cores) for a long
			 * single row of C. */
			if ((K < 4 && M >= 32) || (M == 1 && N >= 16))
				return 0;
			return (double)M * (double)N * (double)K <= 64.0 * 64.0 * 64.0;
		}
		/* NT reads A in place: above this it can be slower than the packed
		 * path when the leading dimensions are 1024 */
		return (double)M * (double)N * (double)K <= 24.0 * 24.0 * 24.0;
#endif
	}

	/* NN, which also covers CblasRowMajor NoTrans/NoTrans via argument swap
	 * in interface/gemm.c. Avoid routing very skinny giant-K/M/N shapes
	 * (e.g. M=1, N=1, K=200000) into the small-matrix scalar tail instead
	 * of vectorized sdot/sgemv. */
	if (M > 128 || N > 128 || K > 256)
		return 0;

	/* Tiny M*N (up to 2x3 / 3x2) with long K is faster in OpenBLAS's standard path. */
	if (M * N <= 6 && M <= 3 && N <= 3 && K > 64)
		return 0;

	/* Medium-to-large M,N with long K amortizes packing in standard GEMM. */
	if (M >= 40 && N >= 40 && K > 64)
		return 0;

	double MNK = (double)M * (double)N * (double)K;
#if defined(HASWELL)
	/* On HASWELL target, OpenBLAS's 8x4 packed GEMM overtakes the unpacked
	 * small kernel above ~24^3 (and ~20^3 for beta != 0). */
	double max_mnk = (beta == 0.0f) ? (24.0 * 24.0 * 24.0) : (20.0 * 20.0 * 20.0);
#else
	/* On ZEN target, beta == 0 wins through 64^3; beta != 0 crosses over
	 * above ~32^3 due to C load-modify-store overhead vs packed GEMM. */
	double max_mnk = (beta == 0.0f) ? (64.0 * 64.0 * 64.0) : (32.0 * 32.0 * 32.0);
#endif
	if (MNK <= max_mnk)
		return 1;
#else
	(void)beta;
	(void)transa;
	(void)transb;
	(void)M;
	(void)N;
	(void)K;
#endif
	return 0;
}
