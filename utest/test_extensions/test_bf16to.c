/* SPDX-License-Identifier: BSD-3-Clause */
#include "utest/openblas_utest.h"
#include "common.h"
#include "cblas.h"
#include <string.h>

#if defined(BUILD_BFLOAT16) && !defined(NO_CBLAS)
CTEST(bf16to, all_encodings)
{
    bfloat16 in[256];
    float out[256];
    double wide[256];
    int hi, lo;

    for (hi = 0; hi < 256; hi++) {
        for (lo = 0; lo < 256; lo++)
            in[lo] = (hi << 8) | lo;
        cblas_sbf16tos(256, in, 1, out, 1);
        cblas_dbf16tod(256, in, 1, wide, 1);
        for (lo = 0; lo < 256; lo++) {
            uint32_t bits = (uint32_t)in[lo] << 16;
            int exponent = (in[lo] >> 7) & 255;
            float expected;
            double expected_wide;

            if (exponent == 0)
                bits &= 0x80000000u;
            if (exponent == 255 && (in[lo] & 127))
                bits |= 0x00400000u;
            memcpy(&expected, &bits, sizeof(expected));
            expected_wide = expected;
            ASSERT_EQUAL(0, memcmp(&out[lo], &expected, sizeof(expected)));
            ASSERT_EQUAL(0, memcmp(&wide[lo], &expected_wide, sizeof(expected_wide)));
        }
    }
}
#endif
