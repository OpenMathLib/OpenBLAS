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
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE
GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF
THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*****************************************************************************/

/* A panels of the SME2 kernels (sme2_gemm_packed.h) from op(A) with contiguous columns. */
/*
 * NEON BFDOT sbgemm kernel for Apple cores (VORTEX) and AmpereOne (AMPERE1): C += alpha * A * B
 * on the packed panels of the level-3 driver, the bfloat16 counterpart of the NEON sgemm kernels.
 *
 * One BFDOT does a two-wide dot product per lane, so the sbgemm copies pack the panels
 * k-pair interleaved (element (row r, k) at [pp * 2w + 2r + (k & 1)]) with the padding
 * zeroed. Two quad loads per operand and k pair (32 bytes = 8 rows or columns): the pairs of
 * rows 0-3 | 4-7 and of columns 0-3 | 4-7. The indexed BFDOT picks the B pair of a column,
 * and each accumulator holds four consecutive rows of one C column - one quad load/store per
 * (column, row group). Blocks of 8 or 4 rows by fewer columns load the B pairs duplicated;
 * blocks of 2 or 1 rows run in scalar code.
 *
 * Without FEAT_BF16 at run time, or in the compiler, plain loops run on the same layout.
 */

#include "common.h"
#include <arm_neon.h>
#include <string.h>
#if defined(__APPLE__)
#include <sys/sysctl.h>
#endif

#define S2BD_UM GEMM_DEFAULT_UNROLL_M
#define S2BD_UN GEMM_DEFAULT_UNROLL_N

#if S2BD_UM != 8 || S2BD_UN != 8
#error "the BFDOT sbgemm kernel needs SBGEMM_UNROLL_M 8 and SBGEMM_UNROLL_N 8"
#endif

/* Group width at offset j0 of a count of n: full groups, then the largest power of two left.
   With SBGEMM_UNROLL_M = SBGEMM_UNROLL_N the driver routes the A side through the O copies
   as well, so both panels come in this grouping. */
static inline int s2bd_w(BLASLONG n, BLASLONG j0) {
  BLASLONG r = n - j0;
  if (r >= S2BD_UN) return S2BD_UN;
  int w = 1;
  while (2 * w <= r) w *= 2;
  return w;
}

static inline FLOAT s2bd_cvt(IFLOAT h) {
  unsigned int u = (unsigned int)h << 16;
  FLOAT f;
  memcpy(&f, &u, sizeof(f));
  return f;
}

/* The vector path: with FEAT_BF16 in the target flags (AMPERE1: -march=armv8.6-a), or with
   clang, which adds it per function below and checks for it at run time. */
#if defined(__ARM_FEATURE_BF16_VECTOR_ARITHMETIC) || defined(__clang__)
#define S2BD_VECTOR 1
#endif

/* FEAT_BF16 at run time: guaranteed by the target flags, or for VORTEX (Apple) from sysctl. */
static inline int s2bd_usable(void) {
#if defined(__ARM_FEATURE_BF16_VECTOR_ARITHMETIC)
  return 1;
#else
  static int ok = -1;
  if (ok < 0) {
#if defined(__APPLE__)
    int v = 0;
    size_t len = sizeof(v);
    ok = sysctlbyname("hw.optional.arm.FEAT_BF16", &v, &len, NULL, 0) == 0 && v;
#else
    ok = 0;
#endif
  }
  return ok;
#endif
}

/* Scalar block of wm rows and wn columns, for tails and for the plain-loop fallback. */
static void s2bd_block(BLASLONG k, const IFLOAT *a, BLASLONG wm, const IFLOAT *b, BLASLONG wn, FLOAT *C,
                       BLASLONG ldc, FLOAT alpha) {
  const BLASLONG pairs = (k + 1) >> 1;
  for (BLASLONG j = 0; j < wn; ++j)
    for (BLASLONG i = 0; i < wm; ++i) {
      FLOAT s = 0;
      for (BLASLONG p = 0; p < pairs; ++p)
        s += s2bd_cvt(a[p * 2 * wm + 2 * i]) * s2bd_cvt(b[p * 2 * wn + 2 * j]) +
             s2bd_cvt(a[p * 2 * wm + 2 * i + 1]) * s2bd_cvt(b[p * 2 * wn + 2 * j + 1]);
      C[i + j * ldc] += alpha * s;
    }
}

#if defined(S2BD_VECTOR)
#if defined(__clang__)
/* The file is built with the NEON flags of its target; the functions here add FEAT_BF16. */
#pragma clang attribute push(__attribute__((target("bf16"))), apply_to = function)
#endif

static inline bfloat16x8_t s2bd_ld(const IFLOAT *p) { return vreinterpretq_bf16_u16(vld1q_u16((const uint16_t *)p)); }

/* Full 8x8 block of C in sixteen quad accumulators, one quad per (column, row group): two quad
   loads per operand and k pair, the B pair of a column selected by the indexed BFDOT. */
static void s2bd_mac(BLASLONG k, const IFLOAT *a, const IFLOAT *b, FLOAT *C, BLASLONG ldc, FLOAT alpha) {
  float32x4_t c00 = vdupq_n_f32(0), c01 = c00, c10 = c00, c11 = c00, c20 = c00, c21 = c00, c30 = c00, c31 = c00;
  float32x4_t c40 = c00, c41 = c00, c50 = c00, c51 = c00, c60 = c00, c61 = c00, c70 = c00, c71 = c00;
  const BLASLONG pairs = (k + 1) >> 1;
  for (BLASLONG l = 0; l < pairs; ++l) {
    const bfloat16x8_t a0 = s2bd_ld(a), a1 = s2bd_ld(a + 8); /* pairs of rows 0-3 | 4-7 */
    const bfloat16x8_t b0 = s2bd_ld(b), b1 = s2bd_ld(b + 8); /* pairs of columns 0-3 | 4-7 */
    a += 2 * S2BD_UM;
    b += 2 * S2BD_UN;
    c00 = vbfdotq_laneq_f32(c00, a0, b0, 0);
    c01 = vbfdotq_laneq_f32(c01, a1, b0, 0);
    c10 = vbfdotq_laneq_f32(c10, a0, b0, 1);
    c11 = vbfdotq_laneq_f32(c11, a1, b0, 1);
    c20 = vbfdotq_laneq_f32(c20, a0, b0, 2);
    c21 = vbfdotq_laneq_f32(c21, a1, b0, 2);
    c30 = vbfdotq_laneq_f32(c30, a0, b0, 3);
    c31 = vbfdotq_laneq_f32(c31, a1, b0, 3);
    c40 = vbfdotq_laneq_f32(c40, a0, b1, 0);
    c41 = vbfdotq_laneq_f32(c41, a1, b1, 0);
    c50 = vbfdotq_laneq_f32(c50, a0, b1, 1);
    c51 = vbfdotq_laneq_f32(c51, a1, b1, 1);
    c60 = vbfdotq_laneq_f32(c60, a0, b1, 2);
    c61 = vbfdotq_laneq_f32(c61, a1, b1, 2);
    c70 = vbfdotq_laneq_f32(c70, a0, b1, 3);
    c71 = vbfdotq_laneq_f32(c71, a1, b1, 3);
  }
#define S2BD_ST(N, LO, HI)                                    \
  do {                                                        \
    FLOAT *p = C + (N) * ldc;                                 \
    vst1q_f32(p, vfmaq_n_f32(vld1q_f32(p), LO, alpha));       \
    vst1q_f32(p + 4, vfmaq_n_f32(vld1q_f32(p + 4), HI, alpha)); \
  } while (0)
  S2BD_ST(0, c00, c01); S2BD_ST(1, c10, c11); S2BD_ST(2, c20, c21); S2BD_ST(3, c30, c31);
  S2BD_ST(4, c40, c41); S2BD_ST(5, c50, c51); S2BD_ST(6, c60, c61); S2BD_ST(7, c70, c71);
#undef S2BD_ST
}

/* Block of WM = 4 or 8 rows and WN <= 8 columns (the tails of a panel): the B pair of each
   column is loaded duplicated across the lanes. WM and WN are constants at each call. */
static inline __attribute__((always_inline)) void s2bd_mac_tail(BLASLONG k, const IFLOAT *a, const int WM,
                                                                const IFLOAT *b, const int WN, FLOAT *C,
                                                                BLASLONG ldc, FLOAT alpha) {
  float32x4_t acc[8][2];
  for (int n = 0; n < WN; ++n) acc[n][0] = acc[n][1] = vdupq_n_f32(0);
  const BLASLONG pairs = (k + 1) >> 1;
  for (BLASLONG l = 0; l < pairs; ++l) {
    const bfloat16x8_t a0 = s2bd_ld(a + l * 2 * WM);
    const bfloat16x8_t a1 = WM == 8 ? s2bd_ld(a + l * 2 * WM + 8) : a0;
    const uint32_t *bp = (const uint32_t *)(b + l * 2 * WN);
    for (int n = 0; n < WN; ++n) {
      const bfloat16x8_t bn = vreinterpretq_bf16_u32(vld1q_dup_u32(bp + n));
      acc[n][0] = vbfdotq_f32(acc[n][0], a0, bn);
      if (WM == 8) acc[n][1] = vbfdotq_f32(acc[n][1], a1, bn);
    }
  }
  for (int n = 0; n < WN; ++n) {
    FLOAT *p = C + n * ldc;
    vst1q_f32(p, vfmaq_n_f32(vld1q_f32(p), acc[n][0], alpha));
    if (WM == 8) vst1q_f32(p + 4, vfmaq_n_f32(vld1q_f32(p + 4), acc[n][1], alpha));
  }
}

static void s2bd_mac_8xn(BLASLONG k, const IFLOAT *a, const IFLOAT *b, BLASLONG wn, FLOAT *C, BLASLONG ldc,
                         FLOAT alpha) {
  switch (wn) {
  case 4: s2bd_mac_tail(k, a, 8, b, 4, C, ldc, alpha); break;
  case 2: s2bd_mac_tail(k, a, 8, b, 2, C, ldc, alpha); break;
  default: s2bd_mac_tail(k, a, 8, b, 1, C, ldc, alpha); break;
  }
}

static void s2bd_mac_4xn(BLASLONG k, const IFLOAT *a, const IFLOAT *b, BLASLONG wn, FLOAT *C, BLASLONG ldc,
                         FLOAT alpha) {
  switch (wn) {
  case 8: s2bd_mac_tail(k, a, 4, b, 8, C, ldc, alpha); break;
  case 4: s2bd_mac_tail(k, a, 4, b, 4, C, ldc, alpha); break;
  case 2: s2bd_mac_tail(k, a, 4, b, 2, C, ldc, alpha); break;
  default: s2bd_mac_tail(k, a, 4, b, 1, C, ldc, alpha); break;
  }
}

/* Columns outer, rows inner: the B group of a column block stays in L1 while the A panel
   streams from L2. */
static void s2bd_drive(BLASLONG m, BLASLONG n, BLASLONG k, FLOAT alpha, const IFLOAT *sa, const IFLOAT *sb,
                       FLOAT *C, BLASLONG ldc) {
  const BLASLONG pairs = (k + 1) >> 1;
  for (BLASLONG j0 = 0; j0 < n;) {
    const BLASLONG wn = s2bd_w(n, j0);
    const IFLOAT *b = sb + j0 * pairs * 2;
    for (BLASLONG i0 = 0; i0 < m;) {
      const BLASLONG wm = s2bd_w(m, i0);
      const IFLOAT *a = sa + i0 * pairs * 2;
      FLOAT *cb = C + i0 + j0 * ldc;
      if (wm == S2BD_UM && wn == S2BD_UN)
        s2bd_mac(k, a, b, cb, ldc, alpha);
      else if (wm == S2BD_UM)
        s2bd_mac_8xn(k, a, b, wn, cb, ldc, alpha);
      else if (wm == 4)
        s2bd_mac_4xn(k, a, b, wn, cb, ldc, alpha);
      else
        s2bd_block(k, a, wm, b, wn, cb, ldc, alpha);
      i0 += wm;
    }
    j0 += wn;
  }
}

#if defined(__clang__)
#pragma clang attribute pop
#endif
#endif

int CNAME(BLASLONG m, BLASLONG n, BLASLONG k, FLOAT alpha, IFLOAT *ba, IFLOAT *bb, FLOAT *C, BLASLONG ldc) {
  if (m <= 0 || n <= 0 || k <= 0) return 0;
#if defined(S2BD_VECTOR)
  if (s2bd_usable()) {
    s2bd_drive(m, n, k, alpha, ba, bb, C, ldc);
    return 0;
  }
#endif
  const BLASLONG pairs = (k + 1) >> 1;
  for (BLASLONG i0 = 0; i0 < m;) {
    const BLASLONG wm = s2bd_w(m, i0);
    for (BLASLONG j0 = 0; j0 < n;) {
      const BLASLONG wn = s2bd_w(n, j0);
      s2bd_block(k, ba + i0 * pairs * 2, wm, bb + j0 * pairs * 2, wn, C + i0 + j0 * ldc, ldc, alpha);
      j0 += wn;
    }
    i0 += wm;
  }
  return 0;
}
