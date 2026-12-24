/*
 * Rare finite-input range recovery for the AArch64 NRM2 kernels.
 * Distributed under the OpenBLAS BSD license (see LICENSE).
 */
#include "common.h"
#include "../generic/nrm2_range.h"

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
