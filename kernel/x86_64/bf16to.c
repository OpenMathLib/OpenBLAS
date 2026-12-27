/***************************************************************************
Copyright (c) 2014, The OpenBLAS Project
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

#include <string.h>
#include "common.h"

#if defined(DOUBLE)
#define FLOAT_TYPE double
#elif defined(SINGLE)
#define FLOAT_TYPE float
#else
#endif

/* Ignore the sign when testing for subnormals and NaNs. Preserve it
 * when flushing to zero, and keep the payload when quieting a NaN. */
static inline float bf16_to_float(bfloat16 b)
{
    uint16_t magnitude = b & 0x7fffu;
    uint16_t value = magnitude < 0x0080u ? b & 0x8000u : b;
    uint32_t bits;
    float result;

    if (magnitude > 0x7f80u)
        value |= 0x0040u;
    bits = (uint32_t)value << 16;
    memcpy(&result, &bits, sizeof(result));
    return result;
}

void CNAME(BLASLONG n, bfloat16 *in, BLASLONG inc_in, FLOAT_TYPE *out, BLASLONG inc_out)
{
    BLASLONG i;

    if (inc_in == 1 && inc_out == 1) {
        for (i = 0; i < n; i++)
            out[i] = bf16_to_float(in[i]);
    } else {
        for (i = 0; i < n; i++)
            out[i * inc_out] = bf16_to_float(in[i * inc_in]);
    }
}
