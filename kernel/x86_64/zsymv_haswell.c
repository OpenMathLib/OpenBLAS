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

/* CSYMV, ZSYMV, CHEMV and ZHEMV kernels for AVX2, and for 512-bit vectors if they
 * are compiled for an AVX512 target.
 *
 * The stored triangle is used twice in one pass, once as it is and once
 * transposed, for four columns at a time.  One source for all kernels: the makefile
 * defines LOWER for the lower triangle, HEMV for a Hermitian matrix, and HEMVREV
 * in addition if its conjugate is meant (row-major storage). */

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

/* CVL: complex numbers per vector */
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

#define STOREU(p, v) SUF(storeu)(p, v)
#define SET1(x) SUF(set1)(x)
#define ZEROV() SUF(setzero)()
#define ADDV(a, b) SUF(add)(a, b)
#define FMADD(a, b, c) SUF(fmadd)(a, b, c)
/* a + b for the real and a - b for the imaginary parts, and the other way round */
#define ADDSUB(a, b) SUF(fmsubadd)(SET1(1), a, b)
#define SUBADD(a, b) SUF(fmaddsub)(SET1(1), a, b)

#if defined(__clang__)
#define UNROLL _Pragma("clang loop unroll(full)")
#elif defined(__GNUC__) && __GNUC__ >= 8
#define UNROLL _Pragma("GCC unroll 16")
#else
#define UNROLL
#endif

#define INLINE static inline __attribute__((always_inline)) TARGET

/* Masks for some of the FLOATs in a vector, first(n) for the first n of them */
#ifdef __AVX512F__
#ifdef DOUBLE
#define ROWMASK __mmask8
#define LOADM(k, p) _mm512_maskz_loadu_pd(k, p)
#define STOREM(k, p, v) _mm512_mask_storeu_pd(p, k, v)
#define KEEP(k, v) _mm512_maskz_mov_pd(k, v)
#else
#define ROWMASK __mmask16
#define LOADM(k, p) _mm512_maskz_loadu_ps(k, p)
#define STOREM(k, p, v) _mm512_mask_storeu_ps(p, k, v)
#define KEEP(k, v) _mm512_maskz_mov_ps(k, v)
#endif
#define ANDNOTM(k, l) ((ROWMASK)(~(k) & (l)))
INLINE ROWMASK first(BLASLONG n) {
  return (ROWMASK)((1U << ((n >= 2 * CVL) ? 2 * CVL : (n <= 0) ? 0 : n)) - 1);
}
#else
#define ROWMASK __m256i
#ifdef DOUBLE
#define LOADM(k, p) _mm256_maskload_pd(p, k)
#define STOREM(k, p, v) _mm256_maskstore_pd(p, k, v)
#define KEEP(k, v) _mm256_and_pd(_mm256_castsi256_pd(k), v)
#else
#define LOADM(k, p) _mm256_maskload_ps(p, k)
#define STOREM(k, p, v) _mm256_maskstore_ps(p, k, v)
#define KEEP(k, v) _mm256_and_ps(_mm256_castsi256_ps(k), v)
#endif
#define ANDNOTM(k, l) _mm256_andnot_si256(k, l)
static const int ones_zeros[16] = {-1, -1, -1, -1, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0};
INLINE ROWMASK first(BLASLONG n) {
  n = (n >= 2 * CVL) ? 2 * CVL : (n <= 0) ? 0 : n;
  return _mm256_loadu_si256((const __m256i *)(ones_zeros + 8 - n * (4 / CVL)));
}
#endif
#define ALL first(2 * CVL)

/* One vector of rows times nc columns: y += A * t, and the sums dr and di for the
 * transposed part.  k: the rows to use, unless all of them (the vector is whole).  In a
 * triangle only the stored elements are used: the diagonal of column j is in row j - row
 * of the vector. */
INLINE void rows(const int triangle, const int whole, ROWMASK k, const int row, const int nc, const FLOAT *a,
		 BLASLONG lda, const FLOAT *x, FLOAT *y, const VEC *tr, const VEC *ti, VEC *dr, VEC *di) {
  VEC xv = whole ? LOADU(x) : LOADM(k, x);
  VEC yv = whole ? LOADU(y) : LOADM(k, y);
  VEC xs = SWAP(xv), yr = ZEROV(), ys = ZEROV();
  int j;

  UNROLL for (j = 0; j < nc; j++) {
    const FLOAT *aj = a + j * lda * 2;
    VEC av = whole ? LOADU(aj) : LOADM(k, aj), as = av;
    if (triangle) {
      const int diag = (j - row) * 2;
      /* the diagonal is used once, in y += A * t, and for a Hermitian matrix only its
       * real part */
#ifdef LOWER
      as = KEEP(ANDNOTM(first(diag + 2), ALL), av);
      av = KEEP(ANDNOTM(first(diag), ALL), av);
#else
      as = KEEP(first(diag), av);
      av = KEEP(first(diag + 2), av);
#endif
#ifdef HEMV
      av = KEEP(ANDNOTM(ANDNOTM(first(diag + 1), first(diag + 2)), ALL), av);
#endif
    }
    yr = FMADD(av, tr[j], yr);
    ys = FMADD(av, ti[j], ys);
    dr[j] = FMADD(as, xv, dr[j]);
    di[j] = FMADD(as, xs, di[j]);
  }
#if defined(HEMV) && defined(HEMVREV)
  yv = ADDV(yv, ADDSUB(SWAP(ys), yr));
#else
  yv = ADDV(yv, SUBADD(yr, SWAP(ys)));
#endif
  if (whole) STOREU(y, yv); else STOREM(k, y, yv);
}

/* Four sums, each over the complex numbers in one of v[0], ..., v[3], next to each other */
INLINE void sums(const VEC *v, VEC *d) {
#if defined(__AVX512F__) && defined(DOUBLE)
  VEC a = ADDV(_mm512_shuffle_f64x2(v[0], v[1], 0x44), _mm512_shuffle_f64x2(v[0], v[1], 0xee));
  VEC b = ADDV(_mm512_shuffle_f64x2(v[2], v[3], 0x44), _mm512_shuffle_f64x2(v[2], v[3], 0xee));
  d[0] = ADDV(_mm512_shuffle_f64x2(a, b, 0x88), _mm512_shuffle_f64x2(a, b, 0xdd));
#elif defined(__AVX512F__)
  VEC a = ADDV(_mm512_shuffle_ps(v[0], v[1], 0x44), _mm512_shuffle_ps(v[0], v[1], 0xee));
  VEC b = ADDV(_mm512_shuffle_ps(v[2], v[3], 0x44), _mm512_shuffle_ps(v[2], v[3], 0xee));
  a = ADDV(_mm512_shuffle_f32x4(a, b, 0x44), _mm512_shuffle_f32x4(a, b, 0xee));
  d[0] = ADDV(_mm512_shuffle_f32x4(a, a, 0x88), _mm512_shuffle_f32x4(a, a, 0xdd));
#elif defined(DOUBLE)
  d[0] = ADDV(_mm256_permute2f128_pd(v[0], v[1], 0x20), _mm256_permute2f128_pd(v[0], v[1], 0x31));
  d[1] = ADDV(_mm256_permute2f128_pd(v[2], v[3], 0x20), _mm256_permute2f128_pd(v[2], v[3], 0x31));
#else
  VEC a = ADDV(_mm256_shuffle_ps(v[0], v[1], 0x44), _mm256_shuffle_ps(v[0], v[1], 0xee));
  VEC b = ADDV(_mm256_shuffle_ps(v[2], v[3], 0x44), _mm256_shuffle_ps(v[2], v[3], 0xee));
  d[0] = ADDV(_mm256_permute2f128_ps(a, b, 0x20), _mm256_permute2f128_ps(a, b, 0x31));
#endif
}

/* the real parts of a and the imaginary parts of b */
#if defined(__AVX512F__) && defined(DOUBLE)
#define BLEND(a, b) _mm512_mask_blend_pd(0xaa, a, b)
#elif defined(__AVX512F__)
#define BLEND(a, b) _mm512_mask_blend_ps(0xaaaa, a, b)
#elif defined(DOUBLE)
#define BLEND(a, b) _mm256_blend_pd(a, b, 0xa)
#else
#define BLEND(a, b) _mm256_blend_ps(a, b, 0xaa)
#endif

/* y += the transposed part.  dr: the sums of ar * xr and ai * xi, di: ar * xi and ai * xr */
INLINE void finish(const int nc, FLOAT *y, const VEC *dr, const VEC *di) {
  VEC r[2], i[2];
  int v;

  sums(dr, r);
  sums(di, i);
  UNROLL for (v = 0; v * CVL < nc; v++) {
    const int whole = nc - v * CVL >= CVL;
    const ROWMASK k = first((nc - v * CVL) * 2);
    VEC yv = whole ? LOADU(y) : LOADM(k, y);
    VEC s = BLEND(r[v], SWAP(i[v])), t = BLEND(SWAP(r[v]), i[v]);
#if defined(HEMV) && !defined(HEMVREV)
    yv = ADDSUB(ADDV(yv, s), t);
#else
    yv = SUBADD(ADDV(yv, s), t);
#endif
    if (whole) STOREU(y, yv); else STOREM(k, y, yv);
    y += CVL * 2;
  }
}

/* nc columns, the diagonal block starts at row and column is.  x is multiplied by alpha
 * already. */
INLINE void columns(BLASLONG m, BLASLONG is, const int nc, const FLOAT *a, BLASLONG lda, const FLOAT *x, FLOAT *y) {
  const int nt = (nc + CVL - 1) / CVL * CVL;    /* rows of the vectors with the diagonal block */
  VEC tr[4], ti[4], dr[4], di[4];
  BLASLONG i;
  int j;

  UNROLL for (j = 0; j < nc; j++) {
    tr[j] = SET1(x[(is + j) * 2]);
    ti[j] = SET1(x[(is + j) * 2 + 1]);
  }
  UNROLL for (j = 0; j < 4; j++) dr[j] = di[j] = ZEROV();
  a += is * lda * 2;
#define ROWS(triangle, whole, k, row) rows(triangle, whole, k, row, nc, a + i * 2, lda, x + i * 2, y + i * 2, tr, ti, dr, di)
#ifdef LOWER
  if (is + nt <= m) {
    UNROLL for (j = 0; j < nt; j += CVL) {
      i = is + j;
      ROWS(1, 1, ALL, j);
    }
    for (i = is + nt; i + CVL <= m; i += CVL) ROWS(0, 1, ALL, 0);
    if (i < m) ROWS(0, 0, first((m - i) * 2), 0);
  } else {
    for (i = is; i < m; i += CVL) ROWS(1, 0, first((m - i) * 2), i - is);
  }
#else
  m = is + nc;
  if (nt <= m) {
    i = 0;
    if (m % CVL) ROWS(0, 0, first((m % CVL) * 2), 0);
    for (i = m % CVL; i < m - nt; i += CVL) ROWS(0, 1, ALL, 0);
    UNROLL for (j = 0; j < nt; j += CVL) {
      i = m - nt + j;
      ROWS(1, 1, ALL, nc - nt + j);
    }
  } else {
    for (i = 0; i < m; i += CVL) ROWS(1, 0, first((m - i) * 2), i - is);
  }
#endif
#undef ROWS
  finish(nc, y + is * 2, dr, di);
}

/* Without this clang keeps the vectors that do not fit into the registers at addresses
 * that are not aligned */
#if defined(__clang__)
__attribute__((force_align_arg_pointer))
#endif
TARGET int CNAME(BLASLONG m, BLASLONG offset, FLOAT alpha_r, FLOAT alpha_i, FLOAT *a, BLASLONG lda,
		 FLOAT *x, BLASLONG incx, FLOAT *y, BLASLONG incy, FLOAT *buffer) {

  FLOAT *X = buffer, *Y = y;
  VEC ar = SET1(alpha_r), ai = SET1(alpha_i);
  BLASLONG i, is, end;

  if (incy != 1) {
    Y = (FLOAT *)(((BLASLONG)(buffer + (m + CVL) * 2) + 4095) & ~4095);
    COPY_K(m, y, incy, Y, 1);
  }
  if (incx != 1) {
    COPY_K(m, x, incx, X, 1);
    x = X;
  }
  for (i = 0; i < m; i += CVL) {
    VEC v = LOADM(first((m - i) * 2), x + i * 2);
    STOREU(X + i * 2, SUBADD(SUF(mul)(v, ar), SUF(mul)(SWAP(v), ai)));
  }

#ifdef LOWER
  is = 0;
  end = offset;
#else
  is = m - offset;
  end = m;
#endif
  for (; is + 4 <= end; is += 4) columns(m, is, 4, a, lda, X, Y);
  switch (end - is) {
  case 3: columns(m, is, 3, a, lda, X, Y); break;
  case 2: columns(m, is, 2, a, lda, X, Y); break;
  case 1: columns(m, is, 1, a, lda, X, Y); break;
  }

  if (incy != 1) COPY_K(m, Y, 1, y, incy);

  return 0;
}
