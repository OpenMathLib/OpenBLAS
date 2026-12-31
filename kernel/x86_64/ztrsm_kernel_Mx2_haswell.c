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


/* CTRSM and ZTRSM kernels for the packing of the HASWELL GEMM kernels: 8
 * (single) or 4 (double precision) rows per panel of A, 2 columns per panel of
 * B.  Compiled for AVX512 targets the same source works on 512-bit vectors.
 *
 * The generic kernels call the GEMM kernel for one block of two columns at a
 * time and then solve it with scalar code.  Here the triangle is solved in
 * registers, for up to three panels of B at once.
 *
 * One source for all kernels: the makefile defines LN, LT, RN or RT, and CONJ
 * for a conjugated triangle. */

/* GCC before version 8 has no pragma to unroll a loop, see UNROLL below */
#if defined(__GNUC__) && !defined(__clang__) && __GNUC__ < 8
#pragma GCC optimize "O3"
#endif

/* GCC before version 4.9 declares the FMA intrinsics only when the whole file is
 * compiled for FMA, but the makefile passes just -mavx2 in DYNAMIC_ARCH builds */
#if defined(__GNUC__) && !defined(__clang__) && __GNUC__ < 5 && !defined(__FMA__)
#pragma GCC target ("avx2,fma")
#endif

#include "common.h"
#include <immintrin.h>
#include <limits.h>

#define UM GEMM_DEFAULT_UNROLL_M
#define UN GEMM_DEFAULT_UNROLL_N

#if UN != 2 || (defined(DOUBLE) && UM != 4) || (!defined(DOUBLE) && UM != 8)
#error "this kernel needs the 8x2 (single) or 4x2 (double precision) packing of HASWELL"
#endif

/* CVL: complex numbers per vector; GR = CVL / 2: rows of a packed panel of B per
 * vector, and also the number of such panels whose rows fill one vector. */
#ifdef __AVX512F__
#define TARGET
#ifdef DOUBLE
#define CVL 4
#define VEC __m512d
#define SUF(name) _mm512_##name##_pd
#define SWAP(v) _mm512_permute_pd(v, 0x55)
#define LOADU(p) _mm512_loadu_pd(p)
#else
#define CVL 8
#define VEC __m512
#define SUF(name) _mm512_##name##_ps
#define SWAP(v) _mm512_permute_ps(v, 0xb1)
#define LOADU(p) _mm512_loadu_ps(p)
#endif
#else
#define TARGET __attribute__((target("avx2,fma")))
/* lddqu, because older versions of GCC split loadu into two halves unless they are
 * told to optimize for Haswell */
#ifdef DOUBLE
#define CVL 2
#define VEC __m256d
#define SUF(name) _mm256_##name##_pd
#define SWAP(v) _mm256_permute_pd(v, 0x5)
#define LOADU(p) _mm256_castsi256_pd(_mm256_lddqu_si256((const __m256i *)(p)))
#else
#define CVL 4
#define VEC __m256
#define SUF(name) _mm256_##name##_ps
#define SWAP(v) _mm256_permute_ps(v, 0xb1)
#define LOADU(p) _mm256_castsi256_ps(_mm256_lddqu_si256((const __m256i *)(p)))
#endif
#endif

#define GR (CVL / 2)
#define STOREU(p, v) SUF(storeu)(p, v)
#define SET1(x) SUF(set1)(x)
#define ZEROV() SUF(setzero)()
#define MULV(a, b) SUF(mul)(a, b)
#define ADDV(a, b) SUF(add)(a, b)
#define SUBV(a, b) SUF(sub)(a, b)
#define FMADD(a, b, c) SUF(fmadd)(a, b, c)
#define FNMADD(a, b, c) SUF(fnmadd)(a, b, c)

/* The loops over registers have constant bounds and must be unrolled completely,
 * else the arrays of vectors stay in memory. */
#if defined(__clang__)
#define UNROLL _Pragma("clang loop unroll(full)")
#elif defined(__GNUC__) && __GNUC__ >= 8
#define UNROLL _Pragma("GCC unroll 16")
#else
#define UNROLL
#endif

#define INLINE static inline __attribute__((always_inline)) TARGET

/* The first n complex numbers of a vector.  Plain narrow moves, not masked
 * ones: the next block reads what this one has just stored. */
INLINE VEC load(const int n, const FLOAT *p) {
  if (n >= CVL) return LOADU(p);
#ifdef __AVX512F__
#ifdef DOUBLE
  if (n == 2) return _mm512_castpd256_pd512(_mm256_loadu_pd(p));
  return _mm512_castpd128_pd512(_mm_loadu_pd(p));
#else
  if (n == 4) return _mm512_castps256_ps512(_mm256_loadu_ps(p));
  if (n == 2) return _mm512_castps128_ps512(_mm_loadu_ps(p));
  return _mm512_castps128_ps512(_mm_loadl_pi(_mm_setzero_ps(), (const __m64 *)p));
#endif
#else
#ifdef DOUBLE
  return _mm256_castpd128_pd256(_mm_loadu_pd(p));
#else
  if (n == 2) return _mm256_castps128_ps256(_mm_loadu_ps(p));
  return _mm256_castps128_ps256(_mm_loadl_pi(_mm_setzero_ps(), (const __m64 *)p));
#endif
#endif
}

INLINE void store(const int n, FLOAT *p, VEC v) {
  if (n >= CVL) { STOREU(p, v); return; }
#ifdef __AVX512F__
#ifdef DOUBLE
  if (n == 2) _mm256_storeu_pd(p, _mm512_castpd512_pd256(v));
  else _mm_storeu_pd(p, _mm512_castpd512_pd128(v));
#else
  if (n == 4) _mm256_storeu_ps(p, _mm512_castps512_ps256(v));
  else if (n == 2) _mm_storeu_ps(p, _mm512_castps512_ps128(v));
  else _mm_storel_pi((__m64 *)p, _mm512_castps512_ps128(v));
#endif
#else
#ifdef DOUBLE
  _mm_storeu_pd(p, _mm256_castpd256_pd128(v));
#else
  if (n == 2) _mm_storeu_ps(p, _mm256_castps256_ps128(v));
  else _mm_storel_pi((__m64 *)p, _mm256_castps256_ps128(v));
#endif
#endif
}

/* i * v */
INLINE VEC times_i(VEC v) {
#if defined(__AVX512F__) && defined(DOUBLE)
  const __m512i sign = _mm512_set4_epi64(0, LLONG_MIN, 0, LLONG_MIN);
  return _mm512_castsi512_pd(_mm512_xor_si512(_mm512_castpd_si512(SWAP(v)), sign));
#elif defined(__AVX512F__)
  const __m512i sign = _mm512_set1_epi64(0x80000000LL);
  return _mm512_castsi512_ps(_mm512_xor_si512(_mm512_castps_si512(SWAP(v)), sign));
#elif defined(DOUBLE)
  return _mm256_xor_pd(SWAP(v), _mm256_setr_pd(-0.0, 0.0, -0.0, 0.0));
#else
  return _mm256_xor_ps(SWAP(v), _mm256_setr_ps(-0.0f, 0.0f, -0.0f, 0.0f, -0.0f, 0.0f, -0.0f, 0.0f));
#endif
}

/* The product of v and an element t of the triangle, or its conjugate.  iv is i * v.
 * The solve subtracts whole products: with one FNMADD each for the real and the
 * imaginary part of t the residuals were 1.1 times larger on average. */
INLINE VEC tri_mul(VEC v, VEC iv, const FLOAT *t) {
#ifndef CONJ
  return FMADD(iv, SET1(t[1]), MULV(v, SET1(t[0])));
#else
  return FNMADD(iv, SET1(t[1]), MULV(v, SET1(t[0])));
#endif
}

/* The update sums up the products of the packed A with the real parts (re) and with
 * the imaginary parts (im) of the packed B.  COMPLEX_SUM puts the sum of the complex
 * products together: with CONJ the triangle is conjugated, that is A on the left
 * and B on the right side. */
#if !defined(CONJ)
#define COMPLEX_SUM(re, im) SUF(fmaddsub)(SET1(1), re, SWAP(im))
#elif defined(LN) || defined(LT)
#define COMPLEX_SUM(re, im) SUF(fmsubadd)(SET1(1), SWAP(im), re)
#else
#define COMPLEX_SUM(re, im) SUF(fmsubadd)(SET1(1), re, SWAP(im))
#endif

/* One column of the packed A times one row of the packed B */
INLINE void products(const int mr, const int nr, const int nc, const int nw,
		     const FLOAT *a, BLASLONG da, const FLOAT *b, BLASLONG db, VEC *re, VEC *im) {
  const int nv = (mr > CVL) ? 2 : 1;
  VEC t[4];
  int v, j;

  UNROLL for (v = 0; v < nr; v++) t[v] = load(mr, a + (v / nv) * da + (v % nv) * CVL * 2);
  UNROLL for (j = 0; j < nc; j++) {
    const FLOAT *bj = b + (j / nw) * db + (j % nw) * 2;
    VEC br = SET1(bj[0]), bi = SET1(bj[1]);
    UNROLL for (v = 0; v < nr; v++) {
      re[j * nr + v] = FMADD(t[v], br, re[j * nr + v]);
      im[j * nr + v] = FMADD(t[v], bi, im[j * nr + v]);
    }
  }
}

/* x = C - A * B for ma panels of mr rows of A, da apart, and nb panels of nw columns
 * of B, db apart. */
INLINE void update(const int mr, const int ma, const int nb, const int nw, BLASLONG len,
		   const FLOAT *a, BLASLONG da, const FLOAT *b, BLASLONG db,
		   const FLOAT *c, BLASLONG ldc, VEC *x) {
  const int nv = (mr > CVL) ? 2 : 1, nr = ma * nv, nc = nb * nw;
  VEC re[12], im[12], re2[12], im2[12];
  /* not a counter: that one may end up on the stack, which slows the loop down */
  const FLOAT *end = b + len * nw * 2;
  int v, j;

  UNROLL for (j = 0; j < nr * nc; j++) re[j] = im[j] = ZEROV();
  if (nr * nc < 4) {
    /* few accumulators cannot hide the latency of the FMA: use two sets */
    UNROLL for (j = 0; j < nr * nc; j++) re2[j] = im2[j] = ZEROV();
    if (len & 1) {
      products(mr, nr, nc, nw, a, da, b, db, re, im);
      a += mr * 2;
      b += nw * 2;
    }
    while (b != end) {
      products(mr, nr, nc, nw, a, da, b, db, re, im);
      products(mr, nr, nc, nw, a + mr * 2, da, b + nw * 2, db, re2, im2);
      a += mr * 4;
      b += nw * 4;
    }
    UNROLL for (j = 0; j < nr * nc; j++) {
      re[j] = ADDV(re[j], re2[j]);
      im[j] = ADDV(im[j], im2[j]);
    }
  } else {
    while (b != end) {
      products(mr, nr, nc, nw, a, da, b, db, re, im);
      a += mr * 2;
      b += nw * 2;
    }
  }
  /* C comes in at the end, as in the GEMM kernels: the rounding errors stay
   * smaller than with C as the start value */
  UNROLL for (j = 0; j < nc; j++)
    UNROLL for (v = 0; v < nr; v++)
      x[j * nr + v] = SUBV(load(mr, c + (j * ldc + v * CVL) * 2), COMPLEX_SUM(re[j * nr + v], im[j * nr + v]));
}

#if defined(LN) || defined(LT)

#ifdef __AVX512F__
#ifdef DOUBLE
#define PERM2(a, i, b) _mm512_permutex2var_pd(a, i, b)
#else
#define PERM2(a, i, b) _mm512_castpd_ps(_mm512_permutex2var_pd(_mm512_castps_pd(a), i, _mm512_castps_pd(b)))
#endif
#endif

/* two columns to the rows of a packed panel */
INLINE void interleave(VEC a, VEC b, VEC *lo, VEC *hi) {
#if defined(__AVX512F__) && defined(DOUBLE)
  *lo = PERM2(a, _mm512_setr_epi64(0, 1, 8, 9, 2, 3, 10, 11), b);
  *hi = PERM2(a, _mm512_setr_epi64(4, 5, 12, 13, 6, 7, 14, 15), b);
#elif defined(__AVX512F__)
  *lo = PERM2(a, _mm512_setr_epi64(0, 8, 1, 9, 2, 10, 3, 11), b);
  *hi = PERM2(a, _mm512_setr_epi64(4, 12, 5, 13, 6, 14, 7, 15), b);
#elif defined(DOUBLE)
  *lo = _mm256_permute2f128_pd(a, b, 0x20);
  *hi = _mm256_permute2f128_pd(a, b, 0x31);
#else
  __m256d l = _mm256_unpacklo_pd(_mm256_castps_pd(a), _mm256_castps_pd(b));
  __m256d h = _mm256_unpackhi_pd(_mm256_castps_pd(a), _mm256_castps_pd(b));
  *lo = _mm256_castpd_ps(_mm256_permute2f128_pd(l, h, 0x20));
  *hi = _mm256_castpd_ps(_mm256_permute2f128_pd(l, h, 0x31));
#endif
}

/* and back */
INLINE void deinterleave(VEC lo, VEC hi, VEC *a, VEC *b) {
#if defined(__AVX512F__) && defined(DOUBLE)
  *a = PERM2(lo, _mm512_setr_epi64(0, 1, 4, 5, 8, 9, 12, 13), hi);
  *b = PERM2(lo, _mm512_setr_epi64(2, 3, 6, 7, 10, 11, 14, 15), hi);
#elif defined(__AVX512F__)
  *a = PERM2(lo, _mm512_setr_epi64(0, 2, 4, 6, 8, 10, 12, 14), hi);
  *b = PERM2(lo, _mm512_setr_epi64(1, 3, 5, 7, 9, 11, 13, 15), hi);
#elif defined(DOUBLE)
  *a = _mm256_permute2f128_pd(lo, hi, 0x20);
  *b = _mm256_permute2f128_pd(lo, hi, 0x31);
#else
  __m256d l = _mm256_castps_pd(_mm256_permute2f128_ps(lo, hi, 0x20));
  __m256d h = _mm256_castps_pd(_mm256_permute2f128_ps(lo, hi, 0x31));
  *a = _mm256_castpd_ps(_mm256_unpacklo_pd(l, h));
  *b = _mm256_castpd_ps(_mm256_unpackhi_pd(l, h));
#endif
}

/* GR x GR transpose of pieces of two complex numbers */
INLINE void turn(VEC *v) {
#if defined(__AVX512F__) && defined(DOUBLE)
  VEC a = v[0], b = v[1];
  v[0] = _mm512_shuffle_f64x2(a, b, 0x44);
  v[1] = _mm512_shuffle_f64x2(a, b, 0xee);
#elif defined(__AVX512F__)
  VEC a = _mm512_shuffle_f32x4(v[0], v[1], 0x88), b = _mm512_shuffle_f32x4(v[2], v[3], 0x88);
  VEC c = _mm512_shuffle_f32x4(v[0], v[1], 0xdd), d = _mm512_shuffle_f32x4(v[2], v[3], 0xdd);
  v[0] = _mm512_shuffle_f32x4(a, b, 0x88);
  v[1] = _mm512_shuffle_f32x4(c, d, 0x88);
  v[2] = _mm512_shuffle_f32x4(a, b, 0xdd);
  v[3] = _mm512_shuffle_f32x4(c, d, 0xdd);
#elif !defined(DOUBLE)
  VEC a = v[0], b = v[1];
  v[0] = _mm256_permute2f128_ps(a, b, 0x20);
  v[1] = _mm256_permute2f128_ps(a, b, 0x31);
#endif
}

/* Solve for np <= GR panels of nw columns and mr rows.  The columns x are turned
 * into one vector per row, so that each step of the substitution handles all
 * columns with one operation.  On the way back full panels are stored to bs in
 * packed form.  A narrower one (nw = 1) is filled up with a column of zeros, and
 * is left to the caller to store. */
INLINE void solve_rows(const int mr, const int np, const int nw, BLASLONG k,
		       FLOAT *tri, FLOAT *bs, VEC *x) {
  const int nv = (mr > CVL) ? 2 : 1, ng = (mr + GR - 1) / GR;
  VEC q[4][4], r[8 + 4], unused;
  int i, j, p, g;

  /* q[g][p]: rows g * GR and following of panel p, in the order of the packed B */
  UNROLL for (g = 0; g < ng; g++)
    UNROLL for (p = np; p < GR; p++) q[g][p] = ZEROV();
  UNROLL for (p = 0; p < np; p++)
    UNROLL for (g = 0; g < nv; g++) {
      VEC a = x[p * UN * nv + g], b = (nw == UN) ? x[(p * UN + 1) * nv + g] : ZEROV();
      if (2 * g + 1 < ng) interleave(a, b, &q[2 * g][p], &q[2 * g + 1][p]);
      else interleave(a, b, &q[2 * g][p], &unused);
    }
  UNROLL for (g = 0; g < ng; g++) {
    turn(q[g]);
    UNROLL for (p = 0; p < GR; p++) r[g * GR + p] = q[g][p];
  }

#ifdef LT
  UNROLL for (i = 0; i < mr; i++) {
    VEC ir = times_i(r[i]);
    r[i] = tri_mul(r[i], ir, tri + (i * mr + i) * 2);
    ir = times_i(r[i]);
    UNROLL for (j = i + 1; j < mr; j++) r[j] = SUBV(r[j], tri_mul(r[i], ir, tri + (i * mr + j) * 2));
  }
#else
  UNROLL for (i = mr - 1; i >= 0; i--) {
    VEC ir = times_i(r[i]);
    r[i] = tri_mul(r[i], ir, tri + (i * mr + i) * 2);
    ir = times_i(r[i]);
    UNROLL for (j = i - 1; j >= 0; j--) r[j] = SUBV(r[j], tri_mul(r[i], ir, tri + (i * mr + j) * 2));
  }
#endif

  UNROLL for (g = 0; g < ng; g++) {
    UNROLL for (p = 0; p < GR; p++) q[g][p] = r[g * GR + p];
    turn(q[g]);
    if (nw == UN)
      UNROLL for (p = 0; p < np; p++) store(mr * UN, bs + (p * k * UN + g * CVL) * 2, q[g][p]);
  }
  UNROLL for (p = 0; p < np; p++)
    UNROLL for (g = 0; g < nv; g++) {
      VEC a, b;
      deinterleave(q[2 * g][p], (2 * g + 1 < ng) ? q[2 * g + 1][p] : ZEROV(), &a, &b);
      x[p * UN * nv + g] = a;
      if (nw == UN) x[(p * UN + 1) * nv + g] = b;
    }
}

/* Solve for the mr rows (a power of two up to UM) and np panels of nw columns in x.
 * The solution goes to C and, in packed form, to bs. */
INLINE void solve(const int mr, const int np, const int nw, BLASLONG k,
		  FLOAT *tri, FLOAT *bs, FLOAT *c, BLASLONG ldc, VEC *x) {
  const int nv = (mr > CVL) ? 2 : 1;
  int v, p, i, j;

  UNROLL for (p = 0; p < np; p += GR)
    solve_rows(mr, (np - p < GR) ? np - p : GR, nw, k, tri, bs + p * k * nw * 2, x + p * nw * nv);
  UNROLL for (j = 0; j < np * nw; j++)
    UNROLL for (v = 0; v < nv; v++) store(mr, c + (j * ldc + v * CVL) * 2, x[j * nv + v]);
  if (nw < UN)
    UNROLL for (i = 0; i < 2 * mr; i++) bs[i] = c[i];
}

/* One block of a left-side solve.  len columns of the packed A at au times the rows
 * of the packed B at bu are subtracted first, then the mr x mr triangle at tri (with
 * inverted diagonal) is solved. */
INLINE void block(const int mr, const int np, const int nw,
		  BLASLONG len, BLASLONG k, FLOAT *au, FLOAT *bu,
		  FLOAT *tri, FLOAT *bs, FLOAT *c, BLASLONG ldc) {
  VEC x[2 * 3 * UN];

#ifdef __AVX512F__
  update(mr, 1, np, nw, len, au, 0, bu, k * nw * 2, c, ldc, x);
#else
  /* there are registers for one panel only */
  const int nv = (mr > CVL) ? 2 : 1;
  int p;
  UNROLL for (p = 0; p < np; p++)
    update(mr, 1, 1, nw, len, au, 0, bu + p * k * nw * 2, 0, c + p * nw * ldc * 2, ldc, x + p * nw * nv);
#endif
  solve(mr, np, nw, k, tri, bs, c, ldc, x);
}

#ifdef __AVX512F__
/* Two neighbouring blocks of UM rows: with one panel of A the many broadcasts of B
 * would limit the speed, not the FMAs.  The arguments are those of the block that is
 * solved first, the other one is next panels of A further. */
INLINE void two_blocks(const int np, const int nw, const int next,
		       BLASLONG len, BLASLONG k, FLOAT *au, FLOAT *bu,
		       FLOAT *tri, FLOAT *bs, FLOAT *c, BLASLONG ldc) {
  const BLASLONG da = next * UM * k * 2, dc = next * UM * 2;
  VEC x[2 * 3 * UN], y[3 * UN];
  int j;

  /* the rows of both blocks come from C next to each other only if next is 1 */
  if (next == 1) update(UM, 2, np, nw, len, au, da, bu, k * nw * 2, c, ldc, x);
  else update(UM, 2, np, nw, len, au + da, -da, bu, k * nw * 2, c + dc, ldc, x);
  UNROLL for (j = 0; j < np * nw; j++) {
    y[j] = x[2 * j + (next < 0)];
    STOREU(c + dc + j * ldc * 2, x[2 * j + (next > 0)]);
  }
  solve(UM, np, nw, k, tri, bs, c, ldc, y);
  block(UM, np, nw, UM, k, tri + da, bs, tri + da + next * UM * UM * 2, bs + next * UM * nw * 2,
	c + dc, ldc);
}
#endif

/* all rows for np panels of nw columns */
INLINE void columns(BLASLONG m, const int np, const int nw, BLASLONG k,
		    FLOAT *a, FLOAT *b, FLOAT *c, BLASLONG ldc, BLASLONG offset) {
  BLASLONG i, kk;

#ifdef LT
#define STEP(mr) do { \
    block(mr, np, nw, kk, k, a, b, a + kk * (mr) * 2, b + kk * nw * 2, c, ldc); \
    a += (mr) * k * 2; \
    c += (mr) * 2; \
    kk += (mr); \
  } while (0)

  kk = offset;
  i = m / UM;
#ifdef __AVX512F__
  for (; i >= 2; i -= 2) {
    two_blocks(np, nw, 1, kk, k, a, b, a + kk * UM * 2, b + kk * nw * 2, c, ldc);
    a += 2 * UM * k * 2;
    c += 2 * UM * 2;
    kk += 2 * UM;
  }
#endif
  for (; i > 0; i--) STEP(UM);
#ifndef DOUBLE
  if (m & 4) STEP(4);
#endif
  if (m & 2) STEP(2);
  if (m & 1) STEP(1);
#else
#define STEP(mr) do { \
    a -= (mr) * k * 2; \
    c -= (mr) * 2; \
    block(mr, np, nw, k - kk, k, a + (mr) * kk * 2, b + nw * kk * 2, \
	  a + (kk - (mr)) * (mr) * 2, b + (kk - (mr)) * nw * 2, c, ldc); \
    kk -= (mr); \
  } while (0)

  kk = m + offset;
  a += m * k * 2;
  c += m * 2;
  if (m & 1) STEP(1);
  if (m & 2) STEP(2);
#ifndef DOUBLE
  if (m & 4) STEP(4);
#endif
  i = m / UM;
#ifdef __AVX512F__
  for (; i >= 2; i -= 2) {
    a -= UM * k * 2;
    c -= UM * 2;
    two_blocks(np, nw, -1, k - kk, k, a + UM * kk * 2, b + nw * kk * 2,
	       a + (kk - UM) * UM * 2, b + (kk - UM) * nw * 2, c, ldc);
    a -= UM * k * 2;
    c -= UM * 2;
    kk -= 2 * UM;
  }
#endif
  for (; i > 0; i--) STEP(UM);
#endif
#undef STEP
}

TARGET int CNAME(BLASLONG m, BLASLONG n, BLASLONG k, FLOAT dummy1, FLOAT dummy2,
		 FLOAT *a, FLOAT *b, FLOAT *c, BLASLONG ldc, BLASLONG offset) {

  for (; n >= 3 * UN; n -= 3 * UN) {
    columns(m, 3, UN, k, a, b, c, ldc, offset);
    b += 3 * UN * k * 2;
    c += 3 * UN * ldc * 2;
  }
  for (; n >= UN; n -= UN) {
    columns(m, 1, UN, k, a, b, c, ldc, offset);
    b += UN * k * 2;
    c += UN * ldc * 2;
  }
  if (n & 1) columns(m, 1, 1, k, a, b, c, ldc, offset);

  return 0;
}

#else /* RN, RT */

/* One block of a right-side solve: mp panels of mr rows (a power of two up to UM)
 * and nw columns.  len columns of the packed A at au times the rows of the packed
 * B at bu are subtracted first, then the nw x nw triangle at tri (with inverted
 * diagonal) is solved.  The solution goes to C and, in packed form, to as. */
INLINE void block(const int mr, const int mp, const int nw,
		  BLASLONG len, BLASLONG k, FLOAT *au, FLOAT *bu,
		  FLOAT *tri, FLOAT *as, FLOAT *c, BLASLONG ldc) {

  const int nv = (mr > CVL) ? 2 : 1, nr = mp * nv;
  VEC x[UN * 4];
  int v, j, q;

  update(mr, mp, 1, nw, len, au, k * mr * 2, bu, 0, c, ldc, x);

#ifdef RN
  UNROLL for (j = 0; j < nw; j++) {
#else
  UNROLL for (j = nw - 1; j >= 0; j--) {
#endif
    UNROLL for (v = 0; v < nr; v++) {
      VEC y = tri_mul(x[j * nr + v], times_i(x[j * nr + v]), tri + (j * nw + j) * 2), iy = times_i(y);
      store(mr, as + ((v / nv) * k * mr + j * mr + (v % nv) * CVL) * 2, y);
      store(mr, c + (j * ldc + v * CVL) * 2, y);
#ifdef RN
      UNROLL for (q = j + 1; q < nw; q++)
#else
      UNROLL for (q = 0; q < j; q++)
#endif
	x[q * nr + v] = SUBV(x[q * nr + v], tri_mul(y, iy, tri + (j * nw + q) * 2));
    }
  }
}

/* all rows for nw columns; the update starts at column ku, the triangle at kt */
INLINE void all_rows(BLASLONG m, const int nw, BLASLONG len, BLASLONG ku, BLASLONG kt,
		     BLASLONG k, FLOAT *a, FLOAT *b, FLOAT *c, BLASLONG ldc) {
  BLASLONG i;

#define STEP(mr, mp) do { \
    block(mr, mp, nw, len, k, a + ku * (mr) * 2, b + ku * nw * 2, \
	  b + kt * nw * 2, a + kt * (mr) * 2, c, ldc); \
    a += (mp) * (mr) * k * 2; \
    c += (mp) * (mr) * 2; \
  } while (0)

  i = m / UM;
#ifdef __AVX512F__
  for (; i >= 4; i -= 4) STEP(UM, 4);
  if (i & 2) STEP(UM, 2);
  i &= 1;
#endif
  for (; i > 0; i--) STEP(UM, 1);
#ifndef DOUBLE
  if (m & 4) STEP(4, 1);
#endif
  if (m & 2) STEP(2, 1);
  if (m & 1) STEP(1, 1);
#undef STEP
}

TARGET int CNAME(BLASLONG m, BLASLONG n, BLASLONG k, FLOAT dummy1, FLOAT dummy2,
		 FLOAT *a, FLOAT *b, FLOAT *c, BLASLONG ldc, BLASLONG offset) {

  BLASLONG j, kk;

#ifdef RN
  kk = -offset;
  for (j = n / UN; j > 0; j--) {
    all_rows(m, UN, kk, 0, kk, k, a, b, c, ldc);
    kk += UN;
    b += UN * k * 2;
    c += UN * ldc * 2;
  }
  if (n & 1) all_rows(m, 1, kk, 0, kk, k, a, b, c, ldc);
#else
  kk = n - offset;
  b += n * k * 2;
  c += n * ldc * 2;
  if (n & 1) {
    b -= k * 2;
    c -= ldc * 2;
    all_rows(m, 1, k - kk, kk, kk - 1, k, a, b, c, ldc);
    kk -= 1;
  }
  for (j = n / UN; j > 0; j--) {
    b -= UN * k * 2;
    c -= UN * ldc * 2;
    all_rows(m, UN, k - kk, kk, kk - UN, k, a, b, c, ldc);
    kk -= UN;
  }
#endif

  return 0;
}

#endif
