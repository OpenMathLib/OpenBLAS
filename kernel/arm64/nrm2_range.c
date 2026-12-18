/*
 * Rare finite-input range recovery for the AArch64 NRM2 kernels.
 * Distributed under the OpenBLAS BSD license (see LICENSE).
 */
#include "common.h"
#include <fenv.h>
#include <stdint.h>
#include <string.h>

/* A binary64 square needs at most 4198 bits in units of 2^-2150.
 * Fewer than 2^64 components (including complex components) need at most
 * 4262 bits. 67 limbs suffice, including carries. Two low guard bits make
 * squares of rounding midpoints integers too. No floating-point arithmetic
 * or precision-dependent long double is used to decide the result.
 */
#define LIMBS 67

static void add_limb(uint64_t *s, int i, uint64_t v)
{
    while (v) {
        uint64_t old = s[i];
        s[i++] += v;
        v = s[i - 1] < old;
    }
}

static void add_square(uint64_t *s, uint64_t m, int shift)
{
    /* m is at most 53 bits. */
    uint64_t a = (uint32_t)m, b = m >> 32;
    uint64_t low_product = a * a, cross = a * b;
    uint64_t lo = low_product + (cross << 33);
    uint64_t hi = b * b + (cross >> 31) + (lo < low_product);
    int i = shift / 64, r = shift % 64;
    add_limb(s, i, lo << r);
    add_limb(s, i + 1, hi << r);
    if (r) {
        add_limb(s, i + 1, lo >> (64 - r));
        add_limb(s, i + 2, hi >> (64 - r));
    }
}

static uint64_t range_significand(uint64_t bits, int fraction)
{
    uint64_t implicit = UINT64_C(1) << fraction;
    return (bits & (implicit - 1)) | (bits >> fraction ? implicit : 0);
}

static int square_shift(uint64_t bits, int fraction)
{
    int e = (int)(bits >> fraction);
    return 2 * (e ? e - 1 : 0) + 2;
}

/* One base-four digit of the squared norm gives one binary root bit.
 * If the prefix is r^2 + rem, the next prefix is (2r)^2 + 4rem + d.
 * Choosing 2r+1 costs 4r+1. Even with a guard bit, r has at most
 * 54 bits and rem <= 2r, so the trial fits in uint64_t. */
static uint64_t rounded_root(const uint64_t *sum, int fraction, uint64_t infinity)
{
    int i = LIMBS - 1, digit, exponent, mode, flags;
    uint64_t root = 0, rem = 0, result, sticky;

    while (i && !sum[i]) --i;
    if (!sum[i]) return 0;
    digit = 32 * i + 31;
    while (!(sum[i] >> (2 * (digit % 32)))) --digit;
    /* A stored value with exponent field e has its squared significand
     * shifted by 2e. The assembly guard guarantees a normal root. */
    exponent = digit - fraction;
    if (exponent < 1) exponent = 1; /* Subnormals use the minimum spacing. */
    mode = fegetround();
    if (exponent >= (int)(infinity >> fraction)) {
        feraiseexcept(FE_OVERFLOW | FE_INEXACT);
        return mode == FE_DOWNWARD || mode == FE_TOWARDZERO ? infinity - 1 : infinity;
    }

    /* Include one additional root bit for midpoint rounding. */
    for (digit = exponent + fraction; digit >= exponent - 1; --digit) {
        uint64_t trial = 4 * root + 1;
        rem = 4 * rem + ((sum[digit / 32] >> (2 * (digit % 32))) & 3);
        root *= 2;
        if (rem >= trial) {
            rem -= trial;
            ++root;
        }
    }
    /* The last digit consumed was exponent-1. Keep any lower bits. */
    i = (exponent - 1) / 32;
    sticky = rem | (sum[i] & ((UINT64_C(1) << (2 * ((exponent - 1) % 32))) - 1));
    while (i > 0) sticky |= sum[--i];
    result = ((uint64_t)(exponent - 1) << fraction) + (root >> 1);
    if ((root & 1) || sticky) {
        flags = FE_INEXACT;
        if (mode == FE_UPWARD ||
            (mode == FE_TONEAREST && (root & 1) && (sticky || (result & 1))))
            ++result;
        if (result == infinity) flags |= FE_OVERFLOW;
        if (result < (UINT64_C(1) << fraction)) flags |= FE_UNDERFLOW;
        feraiseexcept(flags);
    }
    return result;
}

static uint64_t range_bits(BLASLONG n, const void *vx, BLASLONG incx,
                           int components, int single)
{
    uint64_t sum[LIMBS] = {0};
    const unsigned char *x = vx;
    int fraction = single ? 23 : 52;
    int bytes = single ? 4 : 8;
    uint64_t infinity = single ? UINT64_C(0x7f800000) : UINT64_C(0x7ff0000000000000);
    uint64_t sign = infinity | (infinity - 1);
    BLASLONG i;
    int c, have_inf = 0;

    for (i = 0; i < n; ++i) {
        for (c = 0; c < components; ++c) {
            uint64_t bits;
            if (single) {
                uint32_t u;
                memcpy(&u, x + c * bytes, sizeof(u));
                bits = u;
            } else {
                memcpy(&bits, x + c * bytes, sizeof(bits));
            }
            bits &= sign;
            if (!bits) continue;
            /* Normally excluded by the assembly's finite-scale guard.
             * A later NaN can nevertheless leave a finite final scale.
             */
            if (bits > infinity) return bits | (UINT64_C(1) << (fraction - 1));
            if (bits == infinity) have_inf = 1;
            else add_square(sum, range_significand(bits, fraction), square_shift(bits, fraction));
        }
        /* Avoid forming a pointer outside the object after the last item. */
        if (i + 1 < n) x += incx * components * bytes;
    }
    if (have_inf) return infinity;

    return rounded_root(sum, fraction, infinity);
}

#if defined(__GNUC__) && !defined(_WIN32)
__attribute__((visibility("hidden")))
#endif
double openblas_dnrm2_range(BLASLONG n, const double *x, BLASLONG incx, int components)
{
    uint64_t bits = range_bits(n, x, incx, components, 0);
    double result;
    memcpy(&result, &bits, sizeof(result));
    return result;
}

#if defined(__GNUC__) && !defined(_WIN32)
__attribute__((visibility("hidden")))
#endif
float openblas_snrm2_range(BLASLONG n, const float *x, BLASLONG incx, int components)
{
    uint32_t bits = (uint32_t)range_bits(n, x, incx, components, 1);
    float result;
    memcpy(&result, &bits, sizeof(result));
    return result;
}
