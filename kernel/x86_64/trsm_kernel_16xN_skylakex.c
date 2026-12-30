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
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF
THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*****************************************************************************/

/* AVX512 TRSM kernels for the packing of the SkylakeX GEMM kernels: 16 rows
 * per panel of A, 4 (single) or 2 (double precision) columns per panel of B.
 *
 * The generic kernels call the GEMM kernel for one 16 x GEMM_UNROLL_N block at
 * a time and then solve the block with scalar code.  Here one block covers
 * three neighbouring panels, so that the update keeps twelve independent
 * accumulators busy, and the solve works on the same registers.
 *
 * One source for all four kernels: the makefile defines LN, LT, RN or RT. */

/* GCC before version 8 has no pragma to unroll a loop, see UNROLL below */
#if defined(__GNUC__) && !defined(__clang__) && __GNUC__ < 8
#pragma GCC optimize "O3"
#endif

#include "common.h"
#include <immintrin.h>

#ifdef DOUBLE
#define VLEN 8
#define VEC __m512d
#define LOADU(p) _mm512_loadu_pd(p)
#define STOREU(p, v) _mm512_storeu_pd(p, v)
#define SET1(x) _mm512_set1_pd(x)
#define ZEROV() _mm512_setzero_pd()
#define MULV(a, b) _mm512_mul_pd(a, b)
#define ADDV(a, b) _mm512_add_pd(a, b)
#define FNMADD(a, b, c) _mm512_fnmadd_pd(a, b, c)
#define PERM2(a, i, b) _mm512_permutex2var_pd(a, i, b)
#define LANES(a, b, i) _mm512_shuffle_f64x2(a, b, i)
#else
#define VLEN 16
#define VEC __m512
#define LOADU(p) _mm512_loadu_ps(p)
#define STOREU(p, v) _mm512_storeu_ps(p, v)
#define SET1(x) _mm512_set1_ps(x)
#define ZEROV() _mm512_setzero_ps()
#define MULV(a, b) _mm512_mul_ps(a, b)
#define ADDV(a, b) _mm512_add_ps(a, b)
#define FNMADD(a, b, c) _mm512_fnmadd_ps(a, b, c)
#define PERM2(a, i, b) _mm512_permutex2var_ps(a, i, b)
#define LANES(a, b, i) _mm512_shuffle_f32x4(a, b, i)
#endif

#define UM GEMM_DEFAULT_UNROLL_M
#define UN GEMM_DEFAULT_UNROLL_N

#if UM != 16 || (UN != 2 && UN != 4)
#error "this kernel needs the 16x4 or 16x2 packing of SKYLAKEX"
#endif

/* The loops over registers have constant bounds and must be unrolled completely,
 * else the arrays of vectors stay in memory. */
#if defined(__clang__)
#define UNROLL _Pragma("clang loop unroll(full)")
#elif defined(__GNUC__) && __GNUC__ >= 8
#define UNROLL _Pragma("GCC unroll 16")
#else
#define UNROLL
#endif

#define INLINE static inline __attribute__((always_inline))

/* The first n = 16, 8, 4, 2 or 1 elements of a vector.  Plain narrow moves, not
 * masked ones: the next block reads what this one has just stored. */
INLINE VEC load(const int n, const FLOAT *p) {
  if (n >= VLEN) return LOADU(p);
#ifdef DOUBLE
  if (n == 4) return _mm512_castpd256_pd512(_mm256_loadu_pd(p));
  if (n == 2) return _mm512_castpd128_pd512(_mm_loadu_pd(p));
  return _mm512_castpd128_pd512(_mm_load_sd(p));
#else
  if (n == 8) return _mm512_castps256_ps512(_mm256_loadu_ps(p));
  if (n == 4) return _mm512_castps128_ps512(_mm_loadu_ps(p));
  if (n == 2) return _mm512_castps128_ps512(_mm_loadl_pi(_mm_setzero_ps(), (const __m64 *)p));
  return _mm512_castps128_ps512(_mm_load_ss(p));
#endif
}

INLINE void store(const int n, FLOAT *p, VEC v) {
  if (n >= VLEN) STOREU(p, v);
#ifdef DOUBLE
  else if (n == 4) _mm256_storeu_pd(p, _mm512_castpd512_pd256(v));
  else if (n == 2) _mm_storeu_pd(p, _mm512_castpd512_pd128(v));
  else _mm_store_sd(p, _mm512_castpd512_pd128(v));
#else
  else if (n == 8) _mm256_storeu_ps(p, _mm512_castps512_ps256(v));
  else if (n == 4) _mm_storeu_ps(p, _mm512_castps512_ps128(v));
  else if (n == 2) _mm_storel_pi((__m64 *)p, _mm512_castps512_ps128(v));
  else _mm_store_ss(p, _mm512_castps512_ps128(v));
#endif
}

#if defined(LN) || defined(LT)

/* 4x4 transpose of the 128-bit lanes of four vectors */
INLINE void transpose_lanes(VEC *v) {
  VEC a = LANES(v[0], v[1], 0x88), b = LANES(v[2], v[3], 0x88);
  VEC c = LANES(v[0], v[1], 0xdd), d = LANES(v[2], v[3], 0xdd);
  v[0] = LANES(a, b, 0x88);
  v[1] = LANES(c, d, 0x88);
  v[2] = LANES(a, b, 0xdd);
  v[3] = LANES(c, d, 0xdd);
}

/* Solve for np panels of nw columns and mr rows.  The columns x are turned into
 * one vector per row, so that each step of the substitution handles all columns
 * with one operation.  On the way back full panels are stored to bs in packed
 * form.  A narrower one (nw < UN, np = 1) is filled up with columns of zeros, and
 * is left to the caller to store. */
INLINE void solve_rows(const int mr, const int np, const int nw, BLASLONG k,
		       FLOAT *tri, FLOAT *bs, VEC x[2][3 * UN]) {
  const int ng = (mr + 3) / 4;
  VEC r[16], t[4], q[4][4];
  int i, j, p, g;
#ifdef DOUBLE
  const __m512i i0 = _mm512_setr_epi64(0, 8, 1, 9, 2, 10, 3, 11);
  const __m512i i1 = _mm512_setr_epi64(4, 12, 5, 13, 6, 14, 7, 15);
  const __m512i o0 = _mm512_setr_epi64(0, 2, 4, 6, 8, 10, 12, 14);
  const __m512i o1 = _mm512_setr_epi64(1, 3, 5, 7, 9, 11, 13, 15);
#else
  const __m512i i0 = _mm512_setr_epi32(0, 8, 16, 24, 1, 9, 17, 25, 2, 10, 18, 26, 3, 11, 19, 27);
  const __m512i i1 = _mm512_setr_epi32(4, 12, 20, 28, 5, 13, 21, 29, 6, 14, 22, 30, 7, 15, 23, 31);
  const __m512i o0 = _mm512_setr_epi32(0, 4, 8, 12, 16, 20, 24, 28, 1, 5, 9, 13, 17, 21, 25, 29);
  const __m512i o1 = _mm512_setr_epi32(2, 6, 10, 14, 18, 22, 26, 30, 3, 7, 11, 15, 19, 23, 27, 31);
#endif

  /* q[g][p]: rows 4g to 4g+3 of panel p, in the order of the packed B */
  UNROLL for (g = 0; g < ng; g++)
    UNROLL for (p = 0; p < 4; p++) q[g][p] = ZEROV();
  UNROLL for (p = 0; p < np; p++)
    UNROLL for (g = 0; g < ng; g += 2) {
#ifdef DOUBLE
      VEC a = x[g / 2][2 * p], b = x[g / 2][2 * p + 1];
#else
      VEC a = g ? LANES(x[0][4 * p], x[0][4 * p + 1], 0xee) : LANES(x[0][4 * p], x[0][4 * p + 1], 0x44);
      VEC b = g ? LANES(x[0][4 * p + 2], x[0][4 * p + 3], 0xee) : LANES(x[0][4 * p + 2], x[0][4 * p + 3], 0x44);
#endif
      q[g][p] = PERM2(a, i0, b);
      q[g + 1][p] = PERM2(a, i1, b);
    }
  UNROLL for (g = 0; g < ng; g++) {
    UNROLL for (p = 0; p < 4; p++) t[p] = q[g][p];
    transpose_lanes(t);
    UNROLL for (p = 0; p < 4; p++) r[4 * g + p] = t[p];
  }

#ifdef LT
  UNROLL for (i = 0; i < mr; i++) {
    r[i] = MULV(r[i], SET1(tri[i * mr + i]));
    UNROLL for (j = i + 1; j < mr; j++) r[j] = FNMADD(r[i], SET1(tri[i * mr + j]), r[j]);
  }
#else
  UNROLL for (i = mr - 1; i >= 0; i--) {
    r[i] = MULV(r[i], SET1(tri[i * mr + i]));
    UNROLL for (j = i - 1; j >= 0; j--) r[j] = FNMADD(r[i], SET1(tri[i * mr + j]), r[j]);
  }
#endif

  UNROLL for (g = 0; g < ng; g++) {
    UNROLL for (p = 0; p < 4; p++) t[p] = r[4 * g + p];
    transpose_lanes(t);
    UNROLL for (p = 0; p < np; p++) {
      q[g][p] = t[p];
      if (nw == UN) store(mr * UN, bs + p * k * UN + g * VLEN, t[p]);
    }
  }
  UNROLL for (p = 0; p < np; p++) {
#ifdef DOUBLE
    UNROLL for (g = 0; g < ng; g += 2) {
      x[g / 2][2 * p] = PERM2(q[g][p], o0, q[g + 1][p]);
      x[g / 2][2 * p + 1] = PERM2(q[g][p], o1, q[g + 1][p]);
    }
#else
    VEC a = PERM2(q[0][p], o0, q[1][p]), b = PERM2(q[0][p], o1, q[1][p]), c = a, d = b;
    if (mr == 16) {
      c = PERM2(q[2][p], o0, q[3][p]);
      d = PERM2(q[2][p], o1, q[3][p]);
    }
    x[0][4 * p] = LANES(a, c, 0x44);
    x[0][4 * p + 1] = LANES(a, c, 0xee);
    x[0][4 * p + 2] = LANES(b, d, 0x44);
    x[0][4 * p + 3] = LANES(b, d, 0xee);
#endif
  }
}

/* One block of a left-side solve: mr rows (16, 8, 4, 2 or 1) and np panels of
 * nw columns.  len columns of the packed A at au times the rows of the packed
 * B at bu are subtracted first, then the mr x mr triangle at tri (with inverted
 * diagonal) is solved.  The solution goes to C and, in packed form, to bs. */
INLINE void block(const int mr, const int np, const int nw,
		  BLASLONG len, BLASLONG k, FLOAT *au, FLOAT *bu,
		  FLOAT *tri, FLOAT *bs, FLOAT *c, BLASLONG ldc) {

  const int nc = np * nw, nv = (mr > VLEN) ? 2 : 1;
  VEC x[2][3 * UN], y[2][UN], t[2];
  BLASLONG l;
  int v, p, i, j;

  /* sum up from zero and add C at the end, as the GEMM kernels do: the rounding
   * errors stay smaller than with C as the start value */
  UNROLL for (j = 0; j < np * UN; j++)
    UNROLL for (v = 0; v < nv; v++) x[v][j] = ZEROV();

  l = 0;
  if (np == 1) {
    /* too few columns to hide the latency of the FMA: use two sets */
    UNROLL for (j = 0; j < nc; j++)
      UNROLL for (v = 0; v < nv; v++) y[v][j] = ZEROV();
    for (; l + 1 < len; l += 2) {
      UNROLL for (v = 0; v < nv; v++) t[v] = load(mr, au + v * VLEN);
      UNROLL for (j = 0; j < nc; j++) {
	VEC s = SET1(bu[j]);
	UNROLL for (v = 0; v < nv; v++) x[v][j] = FNMADD(t[v], s, x[v][j]);
      }
      UNROLL for (v = 0; v < nv; v++) t[v] = load(mr, au + mr + v * VLEN);
      UNROLL for (j = 0; j < nc; j++) {
	VEC s = SET1(bu[nw + j]);
	UNROLL for (v = 0; v < nv; v++) y[v][j] = FNMADD(t[v], s, y[v][j]);
      }
      au += 2 * mr;
      bu += 2 * nw;
    }
    UNROLL for (j = 0; j < nc; j++)
      UNROLL for (v = 0; v < nv; v++) x[v][j] = ADDV(x[v][j], y[v][j]);
  }
  for (; l < len; l++) {
    UNROLL for (v = 0; v < nv; v++) t[v] = load(mr, au + v * VLEN);
    UNROLL for (p = 0; p < np; p++)
      UNROLL for (j = 0; j < nw; j++) {
	VEC s = SET1(bu[p * k * nw + j]);
	UNROLL for (v = 0; v < nv; v++) x[v][p * nw + j] = FNMADD(t[v], s, x[v][p * nw + j]);
      }
    au += mr;
    bu += nw;
  }
  UNROLL for (j = 0; j < nc; j++)
    UNROLL for (v = 0; v < nv; v++) x[v][j] = ADDV(x[v][j], load(mr, c + j * ldc + v * VLEN));

  solve_rows(mr, np, nw, k, tri, bs, x);

  UNROLL for (j = 0; j < nc; j++)
    UNROLL for (v = 0; v < nv; v++) store(mr, c + j * ldc + v * VLEN, x[v][j]);
  if (nw < UN)
    UNROLL for (i = 0; i < mr; i++)
      UNROLL for (j = 0; j < nw; j++) bs[i * nw + j] = c[i + j * ldc];
}

/* all rows for np panels of nw columns */
INLINE void columns(BLASLONG m, const int np, const int nw, BLASLONG k,
		    FLOAT *a, FLOAT *b, FLOAT *c, BLASLONG ldc, BLASLONG offset) {
  BLASLONG i, kk;

#ifdef LT
#define STEP(mr) do { \
    block(mr, np, nw, kk, k, a, b, a + kk * mr, b + kk * nw, c, ldc); \
    a += mr * k; \
    c += mr; \
    kk += mr; \
  } while (0)

  kk = offset;
  for (i = m / UM; i > 0; i--) STEP(UM);
  if (m & 8) STEP(8);
  if (m & 4) STEP(4);
  if (m & 2) STEP(2);
  if (m & 1) STEP(1);
#else
#define STEP(mr) do { \
    a -= mr * k; \
    c -= mr; \
    block(mr, np, nw, k - kk, k, a + mr * kk, b + nw * kk, \
	  a + (kk - mr) * mr, b + (kk - mr) * nw, c, ldc); \
    kk -= mr; \
  } while (0)

  kk = m + offset;
  a += m * k;
  c += m;
  if (m & 1) STEP(1);
  if (m & 2) STEP(2);
  if (m & 4) STEP(4);
  if (m & 8) STEP(8);
  for (i = m / UM; i > 0; i--) STEP(UM);
#endif
#undef STEP
}

int CNAME(BLASLONG m, BLASLONG n, BLASLONG k, FLOAT dummy1,
	  FLOAT *a, FLOAT *b, FLOAT *c, BLASLONG ldc, BLASLONG offset) {

  for (; n >= 3 * UN; n -= 3 * UN) {
    columns(m, 3, UN, k, a, b, c, ldc, offset);
    b += 3 * UN * k;
    c += 3 * UN * ldc;
  }
  for (; n >= UN; n -= UN) {
    columns(m, 1, UN, k, a, b, c, ldc, offset);
    b += UN * k;
    c += UN * ldc;
  }
#if UN == 4
  if (n & 2) {
    columns(m, 1, 2, k, a, b, c, ldc, offset);
    b += 2 * k;
    c += 2 * ldc;
  }
#endif
  if (n & 1) columns(m, 1, 1, k, a, b, c, ldc, offset);

  return 0;
}

#else /* RN, RT */

/* One block of a right-side solve: mp panels of mr rows (16, 8, 4, 2 or 1) and
 * nw columns.  len columns of the packed A at au times the rows of the packed B
 * at bu are subtracted first, then the nw x nw triangle at tri (with inverted
 * diagonal) is solved.  The solution goes to C and, in packed form, to as. */
INLINE void block(const int mr, const int mp, const int nw,
		  BLASLONG len, BLASLONG k, FLOAT *au, FLOAT *bu,
		  FLOAT *tri, FLOAT *as, FLOAT *c, BLASLONG ldc) {

  const int nv = (mr > VLEN) ? 2 : 1, nr = mp * nv;
  VEC x[UN][6], y[UN][2], t[6];
  BLASLONG l;
  int v, j, q;

/* vector v of a block: offset in the packed panels and in a column of C */
#define AT(v) (((v) / nv) * k * mr + ((v) % nv) * VLEN)
#define CT(v) ((v) * VLEN)

  /* sum up from zero and add C at the end, as the GEMM kernels do: the rounding
   * errors stay smaller than with C as the start value */
  UNROLL for (j = 0; j < nw; j++)
    UNROLL for (v = 0; v < nr; v++) x[j][v] = ZEROV();

  l = 0;
  if (mp == 1) {
    /* too few rows to hide the latency of the FMA: use two sets */
    UNROLL for (j = 0; j < nw; j++)
      UNROLL for (v = 0; v < nr; v++) y[j][v] = ZEROV();
    for (; l + 1 < len; l += 2) {
      UNROLL for (v = 0; v < nr; v++) t[v] = load(mr, au + v * VLEN);
      UNROLL for (j = 0; j < nw; j++) {
	VEC s = SET1(bu[j]);
	UNROLL for (v = 0; v < nr; v++) x[j][v] = FNMADD(t[v], s, x[j][v]);
      }
      UNROLL for (v = 0; v < nr; v++) t[v] = load(mr, au + mr + v * VLEN);
      UNROLL for (j = 0; j < nw; j++) {
	VEC s = SET1(bu[nw + j]);
	UNROLL for (v = 0; v < nr; v++) y[j][v] = FNMADD(t[v], s, y[j][v]);
      }
      au += 2 * mr;
      bu += 2 * nw;
    }
    UNROLL for (j = 0; j < nw; j++)
      UNROLL for (v = 0; v < nr; v++) x[j][v] = ADDV(x[j][v], y[j][v]);
  }
  for (; l < len; l++) {
    UNROLL for (v = 0; v < nr; v++) t[v] = load(mr, au + AT(v));
    UNROLL for (j = 0; j < nw; j++) {
      VEC s = SET1(bu[j]);
      UNROLL for (v = 0; v < nr; v++) x[j][v] = FNMADD(t[v], s, x[j][v]);
    }
    au += mr;
    bu += nw;
  }
  UNROLL for (j = 0; j < nw; j++)
    UNROLL for (v = 0; v < nr; v++) x[j][v] = ADDV(x[j][v], load(mr, c + j * ldc + CT(v)));

#ifdef RN
  UNROLL for (j = 0; j < nw; j++) {
#else
  UNROLL for (j = nw - 1; j >= 0; j--) {
#endif
    VEC d = SET1(tri[j * nw + j]);
    UNROLL for (v = 0; v < nr; v++) {
      x[j][v] = MULV(x[j][v], d);
      store(mr, as + j * mr + AT(v), x[j][v]);
      store(mr, c + j * ldc + CT(v), x[j][v]);
    }
#ifdef RN
    UNROLL for (q = j + 1; q < nw; q++) {
#else
    UNROLL for (q = 0; q < j; q++) {
#endif
      VEC s = SET1(tri[j * nw + q]);
      UNROLL for (v = 0; v < nr; v++) x[q][v] = FNMADD(x[j][v], s, x[q][v]);
    }
  }
#undef AT
#undef CT
}

/* all rows for nw columns; the update starts at column ku, the triangle at kt */
INLINE void all_rows(BLASLONG m, const int nw, BLASLONG len, BLASLONG ku, BLASLONG kt,
		     BLASLONG k, FLOAT *a, FLOAT *b, FLOAT *c, BLASLONG ldc) {
  BLASLONG i;

#define STEP(mr, mp) do { \
    block(mr, mp, nw, len, k, a + ku * mr, b + ku * nw, b + kt * nw, a + kt * mr, c, ldc); \
    a += mp * mr * k; \
    c += mp * mr; \
  } while (0)

  for (i = m / UM; i >= 3; i -= 3) STEP(UM, 3);
  for (; i > 0; i--) STEP(UM, 1);
  if (m & 8) STEP(8, 1);
  if (m & 4) STEP(4, 1);
  if (m & 2) STEP(2, 1);
  if (m & 1) STEP(1, 1);
#undef STEP
}

int CNAME(BLASLONG m, BLASLONG n, BLASLONG k, FLOAT dummy1,
	  FLOAT *a, FLOAT *b, FLOAT *c, BLASLONG ldc, BLASLONG offset) {

  BLASLONG j, kk;

#ifdef RN
  kk = -offset;
  for (j = n / UN; j > 0; j--) {
    all_rows(m, UN, kk, 0, kk, k, a, b, c, ldc);
    kk += UN;
    b += UN * k;
    c += UN * ldc;
  }
#if UN == 4
  if (n & 2) {
    all_rows(m, 2, kk, 0, kk, k, a, b, c, ldc);
    kk += 2;
    b += 2 * k;
    c += 2 * ldc;
  }
#endif
  if (n & 1) all_rows(m, 1, kk, 0, kk, k, a, b, c, ldc);
#else
  kk = n - offset;
  b += n * k;
  c += n * ldc;
  if (n & 1) {
    b -= k;
    c -= ldc;
    all_rows(m, 1, k - kk, kk, kk - 1, k, a, b, c, ldc);
    kk -= 1;
  }
#if UN == 4
  if (n & 2) {
    b -= 2 * k;
    c -= 2 * ldc;
    all_rows(m, 2, k - kk, kk, kk - 2, k, a, b, c, ldc);
    kk -= 2;
  }
#endif
  for (j = n / UN; j > 0; j--) {
    b -= UN * k;
    c -= UN * ldc;
    all_rows(m, UN, k - kk, kk, kk - UN, k, a, b, c, ldc);
    kk -= UN;
  }
#endif

  return 0;
}

#endif
