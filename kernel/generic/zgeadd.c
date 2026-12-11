/***************************************************************************
Copyright (c) 2013, The OpenBLAS Project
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

#include "common.h"

int CNAME(BLASLONG rows, BLASLONG cols, FLOAT alphar, FLOAT alphai, FLOAT *a,
          BLASLONG lda, FLOAT betar, FLOAT betai, FLOAT *b, BLASLONG ldb,
          BLASLONG transa, BLASLONG transb) {
  BLASLONG i;
  FLOAT *aptr, *bptr;
  BLASLONG lda_elem = lda;
  BLASLONG ldb_elem = ldb;
  BLASLONG conja = transa & 2;
  transa &= 1;
  if (rows <= 0)
    return (0);
  if (cols <= 0)
    return (0);

  aptr = a;
  bptr = b;
  lda *= 2;
  ldb *= 2;

  if (alphar == 0.0 && alphai == 0.0) {
    if (!transb) {
      for (i = 0; i < cols; i++) {
        SCAL_K(rows, 0, 0, betar, betai, bptr, 1, NULL, 0, NULL, 0);
        bptr += ldb;
      }
    } else {
      for (i = 0; i < cols; i++) {
        SCAL_K(rows, 0, 0, betar, betai, bptr, ldb_elem, NULL, 0, NULL, 0);
        bptr += 2;
      }
    }
    return (0);
  }
  if (conja) {
    BLASLONG j;
    BLASLONG inc_a = transa ? lda : 2;
    BLASLONG inc_b = transb ? ldb : 2;
    for (i = 0; i < cols; i++) {
      for (j = 0; j < rows; j++) {
        FLOAT ar = aptr[j * inc_a], ai = aptr[j * inc_a + 1];
        FLOAT real = alphar * ar + alphai * ai;
        FLOAT imag = alphai * ar - alphar * ai;
        if (betar != 0.0 || betai != 0.0) {
          FLOAT br = bptr[j * inc_b], bi = bptr[j * inc_b + 1];
          real += betar * br - betai * bi;
          imag += betar * bi + betai * br;
        }
        bptr[j * inc_b] = real;
        bptr[j * inc_b + 1] = imag;
      }
      aptr += transa ? 2 : lda;
      bptr += transb ? 2 : ldb;
    }
    return (0);
  }
  if (!transa && !transb) {
    for (i = 0; i < cols; i++) {
      AXPBY_K(rows, alphar, alphai, aptr, 1, betar, betai, bptr, 1);
      aptr += lda;
      bptr += ldb;
    }
  } else if (transa && !transb) {
    for (i = 0; i < cols; i++) {
      AXPBY_K(rows, alphar, alphai, aptr, lda_elem, betar, betai, bptr, 1);
      aptr += 2;
      bptr += ldb;
    }
  } else if (!transa && transb) {
    for (i = 0; i < cols; i++) {
      AXPBY_K(rows, alphar, alphai, aptr, 1, betar, betai, bptr, ldb_elem);
      aptr += lda;
      bptr += 2;
    }
  } else if (transa && transb) {
    for (i = 0; i < cols; i++) {
      AXPBY_K(rows, alphar, alphai, aptr, lda_elem, betar, betai, bptr,
              ldb_elem);
      aptr += 2;
      bptr += 2;
    }
  }
  return (0);
}
