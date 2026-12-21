/*****************************************************************************
Copyright (c) 2020, The OpenBLAS Project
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

**********************************************************************************/

#include "openblas_utest.h"

/* A finite single-precision reduction identity can hide the winning
 * index, even with only two double-precision inputs. */
#if defined(CORE_RISCV64_ZVL128B) || defined(CORE_RISCV64_ZVL256B) || defined(CORE_X280)
#include <math.h>
#include <float.h>
#ifdef BUILD_DOUBLE
CTEST(index_range, real_double) {
    blasint n = 2, inc = 1;
    double x[2] = {0x1p901, 0x1p900};
    ASSERT_EQUAL(2, BLASFUNC(idmin)(&n, x, &inc));
    ASSERT_EQUAL(2, BLASFUNC(idamin)(&n, x, &inc));
    x[0] = -x[0];
    x[1] = -x[1];
    ASSERT_EQUAL(2, BLASFUNC(idmax)(&n, x, &inc));
}
#endif
#ifdef BUILD_COMPLEX16
CTEST(index_range, complex_double) {
    blasint n = 2, inc = 1;
    double x[4] = {0x1p901, 0, 0, -0x1p900};
    ASSERT_EQUAL(2, BLASFUNC(izamin)(&n, x, &inc));
}
#endif
#if defined(BUILD_SINGLE) && defined(INFINITY)
CTEST(index_range, real_single) {
    blasint n = 2, inc = 1;
    float x[2] = {INFINITY, FLT_MAX};
    ASSERT_EQUAL(2, BLASFUNC(ismin)(&n, x, &inc));
    ASSERT_EQUAL(2, BLASFUNC(isamin)(&n, x, &inc));
    x[0] = -x[0];
    x[1] = -x[1];
    ASSERT_EQUAL(2, BLASFUNC(ismax)(&n, x, &inc));
}
#endif
#if defined(BUILD_COMPLEX) && defined(INFINITY)
CTEST(index_range, complex_single) {
    blasint n = 2, inc = 1;
    float x[4] = {INFINITY, 0, 0, -FLT_MAX};
    ASSERT_EQUAL(2, BLASFUNC(icamin)(&n, x, &inc));
}
#endif
#endif

#define ELEMENTS 50
#define INCREMENT 2

#ifdef BUILD_SINGLE
CTEST(ismin, positive_step_2){
	blasint i;
  blasint N = ELEMENTS, inc = INCREMENT;
  float x[ELEMENTS * INCREMENT];
  for (i = 0; i < N * inc; i ++) {
    x[i] = i + 1000;
  }

  x[8 * inc] = 0;
  blasint index = BLASFUNC(ismin)(&N, x, &inc);
  ASSERT_EQUAL(9, index);
}

CTEST(ismin, negative_step_2){
	blasint i;
  blasint N = ELEMENTS, inc = INCREMENT;
  float x[ELEMENTS * INCREMENT];
  for (i = 0; i < N * inc; i ++) {
    x[i] = - i - 1000;
  }

  x[8 * inc] = -123456.0f;
  blasint index = BLASFUNC(ismin)(&N, x, &inc);
  ASSERT_EQUAL(9, index);
}

CTEST(ismax, positive_step_2){
	blasint i;
  blasint N = ELEMENTS, inc = INCREMENT;
  float x[ELEMENTS * INCREMENT];
  for (i = 0; i < N * inc; i ++) {
    x[i] = i + 1000;
  }

  x[8 * inc] = 123456.0f;
  blasint index = BLASFUNC(ismax)(&N, x, &inc);
  ASSERT_EQUAL(9, index);
}

CTEST(ismax, negative_step_2){
	blasint i;
  blasint N = ELEMENTS, inc = INCREMENT;
  float x[ELEMENTS * INCREMENT];
  for (i = 0; i < N * inc; i ++) {
    x[i] = - i - 1000;
  }

  x[8 * inc] = 0;
  blasint index = BLASFUNC(ismax)(&N, x, &inc);
  ASSERT_EQUAL(9, index);
}
#endif

/* The first tied value is in lane 1 of the first chunk. A later
 * match is in lane 0 for the common RVV vector lengths. */
#if defined(CORE_RISCV64_ZVL256B)
#ifdef BUILD_SINGLE
CTEST(index_tie, real_single) {
    float x[1024];
    blasint n = 1024, inc = 1, i;
    for (i = 0; i < n; ++i) x[i] = 1;
    x[1] = x[512] = 2;
    ASSERT_EQUAL(2, BLASFUNC(isamax)(&n, x, &inc));
    ASSERT_EQUAL(2, BLASFUNC(ismax)(&n, x, &inc));
    x[1] = x[512] = 0;
    ASSERT_EQUAL(2, BLASFUNC(isamin)(&n, x, &inc));
    ASSERT_EQUAL(2, BLASFUNC(ismin)(&n, x, &inc));
}
#endif
#ifdef BUILD_DOUBLE
CTEST(index_tie, real_double) {
    double x[2048];
    blasint n = 1024, inc = 2, i;
    for (i = 0; i < n * inc; ++i) x[i] = 1;
    x[2] = x[1024] = 2;
    ASSERT_EQUAL(2, BLASFUNC(idamax)(&n, x, &inc));
    ASSERT_EQUAL(2, BLASFUNC(idmax)(&n, x, &inc));
    x[2] = x[1024] = 0;
    ASSERT_EQUAL(2, BLASFUNC(idamin)(&n, x, &inc));
    ASSERT_EQUAL(2, BLASFUNC(idmin)(&n, x, &inc));
}
#endif
#ifdef BUILD_COMPLEX
CTEST(index_tie, complex_single) {
    float x[2048];
    blasint n = 1024, inc = 1, i;
    for (i = 0; i < 2 * n; ++i) x[i] = 1;
    x[3] = -2;
    x[1024] = 2;
    ASSERT_EQUAL(2, BLASFUNC(icamax)(&n, x, &inc));
    x[3] = x[1024] = 0;
    ASSERT_EQUAL(2, BLASFUNC(icamin)(&n, x, &inc));
}
#endif
#ifdef BUILD_COMPLEX16
CTEST(index_tie, complex_double) {
    double x[2048];
    blasint n = 1024, inc = 1, i;
    for (i = 0; i < 2 * n; ++i) x[i] = 1;
    x[3] = -2;
    x[1024] = 2;
    ASSERT_EQUAL(2, BLASFUNC(izamax)(&n, x, &inc));
    x[3] = x[1024] = 0;
    ASSERT_EQUAL(2, BLASFUNC(izamin)(&n, x, &inc));
}
#endif
#endif
