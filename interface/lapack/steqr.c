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
*****************************************************************************/

/*
 * xSTEQR: eigenvalues and, optionally, eigenvectors of a symmetric tridiagonal
 * matrix by the implicit QL or QR method.
 *
 * The iteration on D and E is the one of the reference implementation. The
 * plane rotations of each sweep are not applied to Z at once, but collected,
 * and LASRK applies those of many sweeps together. It performs the same
 * operations on each element in the same order, but keeps the part of Z that
 * it works on in the cache, and it can use several threads.
 */

#include <math.h>
#include <float.h>
#include "common.h"

#ifdef DOUBLE
#define LAE2    BLASFUNC(dlae2)
#define LAEV2   BLASFUNC(dlaev2)
#define LAPY2   BLASFUNC(dlapy2)
#define LARTG   BLASFUNC(dlartg)
#define LASCL   BLASFUNC(dlascl)
#define LASRT   BLASFUNC(dlasrt)
#define EPS     (DBL_EPSILON * 0.5)
#define SAFMIN  DBL_MIN
#define SQRT(x) sqrt(x)
#define FABS(x) fabs(x)
#ifdef COMPLEX
#define ERROR_NAME "ZSTEQR"
#else
#define ERROR_NAME "DSTEQR"
#endif
#else
#define LAE2    BLASFUNC(slae2)
#define LAEV2   BLASFUNC(slaev2)
#define LAPY2   BLASFUNC(slapy2)
#define LARTG   BLASFUNC(slartg)
#define LASCL   BLASFUNC(slascl)
#define LASRT   BLASFUNC(slasrt)
#define EPS     (FLT_EPSILON * 0.5f)
#define SAFMIN  FLT_MIN
#define SQRT(x) sqrtf(x)
#define FABS(x) fabsf(x)
#ifdef COMPLEX
#define ERROR_NAME "CSTEQR"
#else
#define ERROR_NAME "SSTEQR"
#endif
#endif

void     LAE2 (FLOAT *, FLOAT *, FLOAT *, FLOAT *, FLOAT *);
void     LAEV2(FLOAT *, FLOAT *, FLOAT *, FLOAT *, FLOAT *, FLOAT *, FLOAT *);
FLOATRET LAPY2(FLOAT *, FLOAT *);
void     LARTG(FLOAT *, FLOAT *, FLOAT *, FLOAT *, FLOAT *);
void     LASCL(char *, blasint *, blasint *, FLOAT *, FLOAT *, blasint *, blasint *, FLOAT *, blasint *, blasint *);
void     LASRT(char *, blasint *, FLOAT *, blasint *);

#define MAXIT 30

/* The collected sweeps, in the format of LASRK. For QL sweeps the columns of Z are counted from the last one. */
typedef struct {
  BLASLONG n, ldz, count, max;
  int backward;
  FLOAT *z, *rot, *buffer;
  BLASLONG first[LASRK_MAX], last[LASRK_MAX];
} sweeps_t;

static void apply_sweeps(sweeps_t *w) {
  BLASLONG ldz = w -> ldz * COMPSIZE;

  if (w -> count > 0)
    LASRK(w -> n * COMPSIZE, w -> count, w -> first, w -> last, w -> rot, w -> max,
	  w -> backward ? w -> z + (w -> n - 1) * ldz : w -> z, w -> backward ? -ldz : ldz, w -> buffer);
  w -> count = 0;
}

/* The place for the rotations of the next sweep, which combine the columns first to last. */
static FLOAT *new_sweep(sweeps_t *w, int backward, BLASLONG first, BLASLONG last) {
  BLASLONG i;

  if (w -> count == w -> max || (w -> count > 0 && w -> backward != backward)) apply_sweeps(w);
  i = w -> count ++;
  w -> backward = backward;
  w -> first[i] = backward ? w -> n - 1 - last  : first;
  w -> last [i] = backward ? w -> n - 1 - first : last;
  return w -> rot + 2 * ((i + w -> first[i]) * w -> max + i);
}

/* Largest absolute value (real) or one-norm (complex) of a tridiagonal matrix, as in the reference xSTEQR. */
static FLOAT norm(BLASLONG n, FLOAT *d, FLOAT *e) {
  BLASLONG i;
  FLOAT t, r = 0;

  for (i = 0; i < n; i++) {
#ifdef COMPLEX
    t = FABS(d[i]);
    if (i < n - 1) t += FABS(e[i]);
    if (i > 0)     t += FABS(e[i - 1]);
    if (r < t || isnan(t)) r = t;
#else
    t = FABS(d[i]);
    if (r < t || isnan(t)) r = t;
    if (i < n - 1) {
      t = FABS(e[i]);
      if (r < t || isnan(t)) r = t;
    }
#endif
  }
  return r;
}

/* ===================================================================== */
OPENBLAS_EXPORT
void NAME(char *COMPZ, blasint *N, FLOAT *d, FLOAT *e, FLOAT *z, blasint *ldZ, FLOAT *work, blasint *Info)
{
  blasint n = *N, ldz = *ldZ, info, izero = 0, ione = 1, len;
  blasint compz_arg = *COMPZ, compz = -1;
  BLASLONG i, j, k, l, m, l1, lsv, lend, lendsv, jtot = 0, nmaxit;
  FLOAT anorm, scale, eps2, ssfmax, ssfmin, tst, b, c, f, g, p, r, s, rt1, rt2, one = 1;
  FLOAT *rot = NULL;
  sweeps_t w;

  PRINT_DEBUG_NAME;

  TOUPPER(compz_arg);
  if (compz_arg == 'N') compz = 0;
  if (compz_arg == 'V') compz = 1;
  if (compz_arg == 'I') compz = 2;

  info = 0;
  if (ldz < 1 || (compz > 0 && ldz < MAX(1, n))) info = 6;
  if (n < 0)     info = 2;
  if (compz < 0) info = 1;
  if (info) {
    BLASFUNC(xerbla)(ERROR_NAME, &info, sizeof(ERROR_NAME) - 1);
    *Info = -info;
    return;
  }

  *Info = 0;
  if (n == 0) return;

  if (n == 1) {
    if (compz == 2) {
      z[0] = 1;
#ifdef COMPLEX
      z[1] = 0;
#endif
    }
    return;
  }

  if (compz == 2) {
    for (j = 0; j < n; j++) {
      memset(z + j * ldz * COMPSIZE, 0, n * COMPSIZE * sizeof(FLOAT));
      z[j * (ldz + 1) * COMPSIZE] = 1;
    }
  }

  IDEBUG_START;
  FUNCTION_PROFILE_START();

  if (compz > 0) {
    w.n        = n;
    w.z        = z;
    w.ldz      = ldz;
    w.count    = 0;
    w.backward = 0;
    w.buffer   = (FLOAT *)blas_memory_alloc(1);
    /* LASRK works in the first half of the buffer. Take fewer sweeps if the rotations do not fit the second one. */
    w.rot      = w.buffer + BUFFER_SIZE / 2 / sizeof(FLOAT);
    for (w.max = LASRK_MAX; w.max > 1; w.max /= 2)
      if (2 * (n + w.max) * w.max * sizeof(FLOAT) <= BUFFER_SIZE / 2) break;
  }

  /* One-based indices, as in the reference implementation. */
  d --;
  e --;

  eps2   = EPS * EPS;
  ssfmax = SQRT(1 / SAFMIN) / 3;
  ssfmin = SQRT(SAFMIN) / eps2;
  nmaxit = (BLASLONG)n * MAXIT;

  /* Find where the matrix splits and process each unreduced block L ... LEND. */
  for (l1 = 1; l1 <= n && jtot < nmaxit; ) {
    if (l1 > 1) e[l1 - 1] = 0;
    for (m = l1; m < n; m++) {
      tst = FABS(e[m]);
      if (tst == 0) break;
      if (tst <= SQRT(FABS(d[m])) * SQRT(FABS(d[m + 1])) * EPS) {
	e[m] = 0;
	break;
      }
    }

    l  = lsv    = l1;
    lend = lendsv = m;
    l1 = m + 1;
    if (lend == l) continue;

    anorm = norm(lend - l + 1, d + l, e + l);
    if (anorm == 0) continue;
    scale = 0;
    if (anorm > ssfmax) scale = ssfmax;
    if (anorm < ssfmin) scale = ssfmin;
    if (scale != 0) {
      len = lend - l + 1;
      LASCL("G", &izero, &izero, &anorm, &scale, &len, &ione, d + l, N, Info);
      len = lend - l;
      LASCL("G", &izero, &izero, &anorm, &scale, &len, &ione, e + l, N, Info);
    }

    /* Choose between the QL and the QR iteration. */
    if (FABS(d[lend]) < FABS(d[l])) {
      lend = lsv;
      l    = lendsv;
    }

    if (lend > l) {

      /* QL iteration: look for a small subdiagonal element. */
      while (l <= lend) {
	for (m = l; m < lend; m++) {
	  tst = FABS(e[m]) * FABS(e[m]);
	  if (tst <= (eps2 * FABS(d[m])) * FABS(d[m + 1]) + SAFMIN) break;
	}
	if (m < lend) e[m] = 0;
	p = d[l];

	if (m == l) {
	  l ++;
	  continue;
	}

	if (m == l + 1) {
	  if (compz > 0) {
	    LAEV2(d + l, e + l, d + l + 1, &rt1, &rt2, &c, &s);
	    rot    = new_sweep(&w, 1, l - 1, l);
	    rot[0] =  c;
	    rot[1] = -s;
	  } else {
	    LAE2(d + l, e + l, d + l + 1, &rt1, &rt2);
	  }
	  d[l]     = rt1;
	  d[l + 1] = rt2;
	  e[l]     = 0;
	  l += 2;
	  continue;
	}

	if (jtot == nmaxit) break;
	jtot ++;

	/* Form the shift. */
	g = (d[l + 1] - p) / (2 * e[l]);
	r = LAPY2(&g, &one);
	g = d[m] - p + (e[l] / (g + (signbit(g) ? -r : r)));
	s = 1;
	c = 1;
	p = 0;

	if (compz > 0) rot = new_sweep(&w, 1, l - 1, m - 1);
	for (i = m - 1; i >= l; i--) {
	  f = s * e[i];
	  b = c * e[i];
	  LARTG(&g, &f, &c, &s, &r);
	  if (i != m - 1) e[i + 1] = r;
	  g = d[i + 1] - p;
	  r = (d[i] - g) * s + 2 * c * b;
	  p = s * r;
	  d[i + 1] = g + p;
	  g = c * r - b;
	  if (compz > 0) {
	    rot[0] = c;
	    rot[1] = s;
	    rot   += 2 * w.max;
	  }
	}
	d[l] -= p;
	e[l]  = g;
      }

    } else {

      /* QR iteration: look for a small superdiagonal element. */
      while (l >= lend) {
	for (m = l; m > lend; m--) {
	  tst = FABS(e[m - 1]) * FABS(e[m - 1]);
	  if (tst <= (eps2 * FABS(d[m])) * FABS(d[m - 1]) + SAFMIN) break;
	}
	if (m > lend) e[m - 1] = 0;
	p = d[l];

	if (m == l) {
	  l --;
	  continue;
	}

	if (m == l - 1) {
	  if (compz > 0) {
	    LAEV2(d + l - 1, e + l - 1, d + l, &rt1, &rt2, &c, &s);
	    rot    = new_sweep(&w, 0, l - 2, l - 1);
	    rot[0] = c;
	    rot[1] = s;
	  } else {
	    LAE2(d + l - 1, e + l - 1, d + l, &rt1, &rt2);
	  }
	  d[l - 1] = rt1;
	  d[l]     = rt2;
	  e[l - 1] = 0;
	  l -= 2;
	  continue;
	}

	if (jtot == nmaxit) break;
	jtot ++;

	/* Form the shift. */
	g = (d[l - 1] - p) / (2 * e[l - 1]);
	r = LAPY2(&g, &one);
	g = d[m] - p + (e[l - 1] / (g + (signbit(g) ? -r : r)));
	s = 1;
	c = 1;
	p = 0;

	if (compz > 0) rot = new_sweep(&w, 0, m - 1, l - 1);
	for (i = m; i < l; i++) {
	  f = s * e[i];
	  b = c * e[i];
	  LARTG(&g, &f, &c, &s, &r);
	  if (i != m) e[i - 1] = r;
	  g = d[i] - p;
	  r = (d[i + 1] - g) * s + 2 * c * b;
	  p = s * r;
	  d[i] = g + p;
	  g = c * r - b;
	  if (compz > 0) {
	    rot[0] = c;
	    rot[1] = s;
	    rot   += 2 * w.max;
	  }
	}
	d[l]    -= p;
	e[l - 1] = g;
      }
    }

    if (scale != 0) {
      len = lendsv - lsv + 1;
      LASCL("G", &izero, &izero, &scale, &anorm, &len, &ione, d + lsv, N, Info);
      len = lendsv - lsv;
      LASCL("G", &izero, &izero, &scale, &anorm, &len, &ione, e + lsv, N, Info);
    }
  }

  if (compz > 0) {
    apply_sweeps(&w);
    blas_memory_free(w.buffer);
  }

  if (jtot >= nmaxit) {

    /* No convergence: count the off-diagonal elements that are left. */
    for (i = 1; i < n; i++) if (e[i] != 0) (*Info) ++;

  } else if (compz == 0) {

    LASRT("I", N, d + 1, Info);

  } else {

    /* Selection sort, to minimize swaps of the eigenvectors. */
    for (i = 1; i < n; i++) {
      k = i;
      p = d[i];
      for (j = i + 1; j <= n; j++) {
	if (d[j] < p) {
	  k = j;
	  p = d[j];
	}
      }
      if (k != i) {
	d[k] = d[i];
	d[i] = p;
#ifdef COMPLEX
	SWAP_K(n, 0, 0, ZERO, ZERO, z + (i - 1) * ldz * COMPSIZE, 1, z + (k - 1) * ldz * COMPSIZE, 1, NULL, 0);
#else
	SWAP_K(n, 0, 0, ZERO, z + (i - 1) * ldz, 1, z + (k - 1) * ldz, 1, NULL, 0);
#endif
      }
    }
  }

  FUNCTION_PROFILE_END(COMPSIZE * COMPSIZE, n * n, n * n * n);
  IDEBUG_END;
}
