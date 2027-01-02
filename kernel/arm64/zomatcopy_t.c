#include "common.h"

static inline void copy_element(FLOAT *dst, const FLOAT *src, FLOAT ar, FLOAT ai)
{
#ifdef CONJ
    dst[0] = ar * src[0] + ai * src[1];
    dst[1] = -ar * src[1] + ai * src[0];
#else
    dst[0] = ar * src[0] - ai * src[1];
    dst[1] = ar * src[1] + ai * src[0];
#endif
}

int CNAME(BLASLONG rows, BLASLONG cols, FLOAT alpha_r, FLOAT alpha_i,
          FLOAT *a, BLASLONG lda, FLOAT *b, BLASLONG ldb)
{
#ifdef ROWM
    const BLASLONG outer = rows, inner = cols;
#else
    const BLASLONG outer = cols, inner = rows;
#endif
    BLASLONG i, j, k;

    /* Group contiguous output or regularly aligned strides. For odd
       strides the simple loop already distributes stores across cache sets. */
    const BLASLONG grouped = (inner == 1 || ldb % 8 == 0) ? outer - outer % 8 : 0;

    /* Read eight adjacent source vectors together so each strided
       destination visit writes eight consecutive complex elements. */
    for (i = 0; i < grouped; i += 8) {
        for (j = 0; j < inner; j++) {
            for (k = 0; k < 8; k++)
                copy_element(b + 2 * (j * ldb + i + k),
                             a + 2 * ((i + k) * lda + j), alpha_r, alpha_i);
        }
    }
    for (; i < outer; i++) {
        for (j = 0; j < inner; j++)
            copy_element(b + 2 * (j * ldb + i), a + 2 * (i * lda + j), alpha_r, alpha_i);
    }
    return 0;
}
