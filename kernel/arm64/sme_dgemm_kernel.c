//#include <algorithm>
#include <arm_neon.h>
//#include <cstddef>
#include <stddef.h>
#include <stdalign.h>
#include <stdbool.h>
#include <stdio.h>
#include "common.h"
#include "sme_gemm_buffer.h"
#include "sme_fpsr.h"
#include "sme2_gemm_detect.h"
#ifdef HAVE_SME2_GEMM
#include "sme2_gemm_impl.h"
#endif
#ifndef stdmin
#define stdmin(a,b)   (a>b? b:a)
#endif

#define KERNEL_ALPHA 0
#define USE_VECTORIZED_PACKING 1


// ========================================================================
// OPTIMIZED CACHE BLOCKING PARAMETERS
// ========================================================================
#define MC  256
#define KC  512
#define NC  1024

// ========================================================================
// PURE-SME MACRO-KERNEL: a tile of 2 VL x 2 VL (Fused Beta Scaling)
// ========================================================================
static inline void dgemm_sme_compute_tile(int current_K, const double *A_ptr, const double *B_ptr, double *C_ptr, ptrdiff_t ldc, int beta_mode, const double *beta_ptr)
{
    ptrdiff_t ldc_bytes = ldc * sizeof(double);

    asm volatile(
    "smstart\n\t"
    "cntd x9\n\t" /* rows of a ZA tile */
    // Enable all 64-bit (double precision) lanes in predicate register p0
    "ptrue p0.d\n\t"

    // =========================================================
    // PHASE 1: INITIALIZE 'ZA' ACCUMULATOR
    // =========================================================
    "cmp %w[beta_mode], #0\n\t"
    "b.eq 10f\n\t" // Jump to zero_za
    "cmp %w[beta_mode], #1\n\t"
    "b.eq 11f\n\t" // Jump to scale_beta
    "b 12f\n\t"    // Jump to direct_load (default)

    // --- PATH 0: beta == 0.0 (Instant Zero) ---
    "10:\n\t"
    "zero {za}\n\t"
    "b 19f\n\t" // Done with Phase 1

    // --- PATH 1: beta != 1.0 (Vectorized Load & Scale) ---
    "11:\n\t"
    "ld1rd z31.d, p0/z, [%[beta_ptr]]\n\t" // Load and replicate beta into z31
    "mov w12, #0\n\t"
    "mov x13, %[c]\n\t"

    "110:\n\t"
    "ld1d z0.d, p0/z, [x13]\n\t"
    "fmul z0.d, p0/m, z0.d, z31.d\n\t"
    "mova za0v.d[w12, 0], p0/m, z0.d\n\t"

    "addvl x14, x13, #1\n\t"
    "ld1d z1.d, p0/z, [x14]\n\t"
    "fmul z1.d, p0/m, z1.d, z31.d\n\t"
    "mova za2v.d[w12, 0], p0/m, z1.d\n\t"

    "add x13, x13, %[ldc_bytes]\n\t"
    "add w12, w12, #1\n\t"
    "cmp w12, w9\n\t"
    "b.ne 110b\n\t"

    "mov w15, #0\n\t"
    "111:\n\t"
    "ld1d z0.d, p0/z, [x13]\n\t"
    "fmul z0.d, p0/m, z0.d, z31.d\n\t"
    "mova za1v.d[w15, 0], p0/m, z0.d\n\t"

    "addvl x14, x13, #1\n\t"
    "ld1d z1.d, p0/z, [x14]\n\t"
    "fmul z1.d, p0/m, z1.d, z31.d\n\t"
    "mova za3v.d[w15, 0], p0/m, z1.d\n\t"

    "add x13, x13, %[ldc_bytes]\n\t"
    "add w15, w15, #1\n\t"
    "cmp w15, w9\n\t"
    "b.ne 111b\n\t"
    "b 19f\n\t" // Done with Phase 1

    // --- PATH 2: k > 0 or beta == 1.0 (Standard Direct Load) ---
    "12:\n\t"
    "mov w12, #0\n\t"
    "mov x13, %[c]\n\t"

    "100:\n\t"
    "ld1d {za0v.d[w12, 0]}, p0/z, [x13]\n\t"
    "addvl x14, x13, #1\n\t"
    "ld1d {za2v.d[w12, 0]}, p0/z, [x14]\n\t"
    "add x13, x13, %[ldc_bytes]\n\t"
    "add w12, w12, #1\n\t"
    "cmp w12, w9\n\t"
    "b.ne 100b\n\t"

    "mov w15, #0\n\t"
    "101:\n\t"
    "ld1d {za1v.d[w15, 0]}, p0/z, [x13]\n\t"
    "addvl x14, x13, #1\n\t"
    "ld1d {za3v.d[w15, 0]}, p0/z, [x14]\n\t"
    "add x13, x13, %[ldc_bytes]\n\t"
    "add w15, w15, #1\n\t"
    "cmp w15, w9\n\t"
    "b.ne 101b\n\t"

    "19:\n\t" // Entry point for Phase 2

    // =========================================================
    // PHASE 2: COMPUTE (ZA += A * B)
    // =========================================================
    "mov w10, %w[k]\n\t"
    "cbz w10, 3f\n\t"

    "lsr w11, w10, #2\n\t"
    "cbz w11, 12f\n\t"

    "11:\n\t"
    "ld1d z0.d, p0/z, [%[a], #0, mul vl]\n\t"
    "ld1d z1.d, p0/z, [%[a], #1, mul vl]\n\t"
    "ld1d z2.d, p0/z, [%[b], #0, mul vl]\n\t"
    "ld1d z3.d, p0/z, [%[b], #1, mul vl]\n\t"

    "ld1d z4.d, p0/z, [%[a], #2, mul vl]\n\t"
    "ld1d z5.d, p0/z, [%[a], #3, mul vl]\n\t"
    "ld1d z6.d, p0/z, [%[b], #2, mul vl]\n\t"
    "ld1d z7.d, p0/z, [%[b], #3, mul vl]\n\t"

    "ld1d z8.d, p0/z, [%[a], #4, mul vl]\n\t"
    "ld1d z9.d, p0/z, [%[a], #5, mul vl]\n\t"
    "ld1d z10.d, p0/z, [%[b], #4, mul vl]\n\t"
    "ld1d z11.d, p0/z, [%[b], #5, mul vl]\n\t"

    "ld1d z12.d, p0/z, [%[a], #6, mul vl]\n\t"
    "ld1d z13.d, p0/z, [%[a], #7, mul vl]\n\t"
    "ld1d z14.d, p0/z, [%[b], #6, mul vl]\n\t"
    "ld1d z15.d, p0/z, [%[b], #7, mul vl]\n\t"

    "fmopa za0.d, p0/m, p0/m, z0.d, z2.d\n\t"
    "fmopa za1.d, p0/m, p0/m, z0.d, z3.d\n\t"
    "fmopa za2.d, p0/m, p0/m, z1.d, z2.d\n\t"
    "fmopa za3.d, p0/m, p0/m, z1.d, z3.d\n\t"

    "fmopa za0.d, p0/m, p0/m, z4.d, z6.d\n\t"
    "fmopa za1.d, p0/m, p0/m, z4.d, z7.d\n\t"
    "fmopa za2.d, p0/m, p0/m, z5.d, z6.d\n\t"
    "fmopa za3.d, p0/m, p0/m, z5.d, z7.d\n\t"

    "fmopa za0.d, p0/m, p0/m, z8.d, z10.d\n\t"
    "fmopa za1.d, p0/m, p0/m, z8.d, z11.d\n\t"
    "fmopa za2.d, p0/m, p0/m, z9.d, z10.d\n\t"
    "fmopa za3.d, p0/m, p0/m, z9.d, z11.d\n\t"

    "fmopa za0.d, p0/m, p0/m, z12.d, z14.d\n\t"
    "fmopa za1.d, p0/m, p0/m, z12.d, z15.d\n\t"
    "fmopa za2.d, p0/m, p0/m, z13.d, z14.d\n\t"
    "fmopa za3.d, p0/m, p0/m, z13.d, z15.d\n\t"

    "addvl %[a], %[a], #8\n\t"
    "addvl %[b], %[b], #8\n\t"
    "subs w11, w11, #1\n\t"
    "b.ne 11b\n\t"

    // --- Remainder Loop ---
    "12:\n\t"
    "and w10, w10, #3\n\t"
    "cbz w10, 3f\n\t"

    "13:\n\t"
    "ld1d z0.d, p0/z, [%[a], #0, mul vl]\n\t"
    "ld1d z1.d, p0/z, [%[a], #1, mul vl]\n\t"
    "ld1d z2.d, p0/z, [%[b], #0, mul vl]\n\t"
    "ld1d z3.d, p0/z, [%[b], #1, mul vl]\n\t"
    "fmopa za0.d, p0/m, p0/m, z0.d, z2.d\n\t"
    "fmopa za1.d, p0/m, p0/m, z0.d, z3.d\n\t"
    "fmopa za2.d, p0/m, p0/m, z1.d, z2.d\n\t"
    "fmopa za3.d, p0/m, p0/m, z1.d, z3.d\n\t"
    "addvl %[a], %[a], #2\n\t"
    "addvl %[b], %[b], #2\n\t"
    "subs w10, w10, #1\n\t"
    "b.ne 13b\n\t"

    // =========================================================
    // PHASE 3: STORE 'ZA' ACCUMULATOR BACK TO MATRIX 'C'
    // =========================================================
    "3:\n\t"
    "mov w12, #0\n\t"
    "mov x13, %[c]\n\t"

    "200:\n\t"
    "st1d {za0v.d[w12, 0]}, p0, [x13]\n\t"
    "addvl x14, x13, #1\n\t"
    "st1d {za2v.d[w12, 0]}, p0, [x14]\n\t"
    "add x13, x13, %[ldc_bytes]\n\t"
    "add w12, w12, #1\n\t"
    "cmp w12, w9\n\t"
    "b.ne 200b\n\t"

    "mov w15, #0\n\t"
    "201:\n\t"
    "st1d {za1v.d[w15, 0]}, p0, [x13]\n\t"
    "addvl x14, x13, #1\n\t"
    "st1d {za3v.d[w15, 0]}, p0, [x14]\n\t"
    "add x13, x13, %[ldc_bytes]\n\t"
    "add w15, w15, #1\n\t"
    "cmp w15, w9\n\t"
    "b.ne 201b\n\t"
    "smstop\n\t"
    "msr fpsr, xzr\n\t"
    : [a] "+&r"(A_ptr), [b] "+&r"(B_ptr)
    : [k] "r"(current_K), [c] "r"(C_ptr), [ldc_bytes] "r"(ldc_bytes), [beta_mode] "r"(beta_mode), [beta_ptr] "r"(beta_ptr)
    : "x9", "x10", "x11", "x12", "x13", "x14", "w15", "memory", "cc",
       "v0", "v1", "v2", "v3", "v4", "v5", "v6", "v7", "v8", "v9",
       "v10", "v11", "v12", "v13", "v14", "v15", "v16", "v17", "v18",
       "v19", "v20", "v21", "v22", "v23", "v24", "v25", "v26", "v27",
       "v28", "v29", "v30", "v31",
       "z0", "z1", "z2", "z3", "z4", "z5", "z6", "z7", "z8", "z9",
       "z10", "z11", "z12", "z13", "z14", "z15", "z16", "z17", "z18",
       "z19", "z20", "z21", "z22", "z23", "z24", "z25", "z26", "z27",
       "z28", "z29", "z30", "z31", "p0", "p1", "p2", "p3", "p4",
       "p5", "p6", "p7", "p8", "p9", "p10", "p11", "p12", "p13", "p14", "p15" SME_ZA_CLOBBER);


}

/* A tile of m (<= 2 VL) rows and n (<= 2 VL) columns of C, read and written in place:
   predicated rows (whilelt), columns bounded by the slice loops. */
static inline void dgemm_sme_compute_tile_mn(blasint current_K, const double *A_ptr, const double *B_ptr, double *C_ptr, size_t ldc, blasint beta_mode, const double *beta_ptr, int64_t m, int64_t n)
{
    size_t ldc_bytes = ldc * sizeof(double);

    asm volatile("smstart\n\t"
                 "cntd x9\n\t"                       /* rows (and columns) of a ZA tile */
                 "ptrue p0.d\n\t"
                 "whilelt p1.d, xzr, %[m]\n\t"      /* rows 0 .. VL-1 that exist */
                 "whilelt p2.d, x9, %[m]\n\t"       /* rows VL .. 2VL-1 that exist */
                 "cmp %[n], x9\n\t"
                 "csel x11, %[n], x9, lt\n\t"           /* columns in za0/za2: min(n, VL) >= 1 */
                 "sub x8, %[n], x11\n\t"                /* columns in za1/za3 */
                 "zero {za}\n\t"
                 "cmp %w[beta_mode], #0\n\t"
                 "b.eq 19f\n\t"
                 "mov x13, %[c]\n\t"
                 "cmp %w[beta_mode], #1\n\t"
                 "b.ne 12f\n\t"

                 "ld1rd z31.d, p0/z, [%[beta_ptr]]\n\t"
                 "mov w12, #0\n\t"
                 "110:\n\t"
                 "ld1d z0.d, p1/z, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "ld1d z1.d, p2/z, [x14]\n\t"
                 "fmul z0.d, p0/m, z0.d, z31.d\n\t"
                 "fmul z1.d, p0/m, z1.d, z31.d\n\t"
                 "mova za0v.d[w12, 0], p0/m, z0.d\n\t"
                 "mova za2v.d[w12, 0], p0/m, z1.d\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 110b\n\t"
                 "cbz x8, 19f\n\t"
                 "mov w15, #0\n\t"
                 "111:\n\t"
                 "ld1d z0.d, p1/z, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "ld1d z1.d, p2/z, [x14]\n\t"
                 "fmul z0.d, p0/m, z0.d, z31.d\n\t"
                 "fmul z1.d, p0/m, z1.d, z31.d\n\t"
                 "mova za1v.d[w15, 0], p0/m, z0.d\n\t"
                 "mova za3v.d[w15, 0], p0/m, z1.d\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w15, w15, #1\n\t"
                 "cmp w15, w8\n\t"
                 "b.ne 111b\n\t"
                 "b 19f\n\t"

                 "12:\n\t"
                 "mov w12, #0\n\t"
                 "100:\n\t"
                 "ld1d {za0v.d[w12, 0]}, p1/z, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "ld1d {za2v.d[w12, 0]}, p2/z, [x14]\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 100b\n\t"
                 "cbz x8, 19f\n\t"
                 "mov w15, #0\n\t"
                 "101:\n\t"
                 "ld1d {za1v.d[w15, 0]}, p1/z, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "ld1d {za3v.d[w15, 0]}, p2/z, [x14]\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w15, w15, #1\n\t"
                 "cmp w15, w8\n\t"
                 "b.ne 101b\n\t"

                                  "19:\n\t"
                 "lsl w14, w9, #4\n\t"                   /* short K: the full loop below, the sums would cost more than they save */
                 "cmp %w[k], w14\n\t"
                 "b.lt 49f\n\t"
                 "cmp %[m], x9\n\t"
                 "cset w14, le\n\t"                      /* bit 0: the rows fit in za0/za1 */
                 "cmp %[n], x9\n\t"
                 "cset w15, le\n\t"                      /* bit 1: the columns fit in za0/za2 */
                 "orr w14, w14, w15, lsl #1\n\t"
                 "cbnz w14, 50f\n\t"                     /* either: only the outer products needed, below */
                 "49:\n\t"
                 "mov w10, %w[k]\n\t"
                 "lsr w16, w10, #2\n\t"
                 "and w10, w10, #3\n\t"
                 "cbz w16, 21f\n\t"
                 "20:\n\t"
                 "ld1d z0.d, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1d z1.d, p0/z, [%[a], #1, mul vl]\n\t"
                 "ld1d z2.d, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1d z3.d, p0/z, [%[b], #1, mul vl]\n\t"
                 "ld1d z4.d, p0/z, [%[a], #2, mul vl]\n\t"
                 "ld1d z5.d, p0/z, [%[a], #3, mul vl]\n\t"
                 "ld1d z6.d, p0/z, [%[b], #2, mul vl]\n\t"
                 "ld1d z7.d, p0/z, [%[b], #3, mul vl]\n\t"
                 "ld1d z8.d, p0/z, [%[a], #4, mul vl]\n\t"
                 "ld1d z9.d, p0/z, [%[a], #5, mul vl]\n\t"
                 "ld1d z10.d, p0/z, [%[b], #4, mul vl]\n\t"
                 "ld1d z11.d, p0/z, [%[b], #5, mul vl]\n\t"
                 "ld1d z12.d, p0/z, [%[a], #6, mul vl]\n\t"
                 "ld1d z13.d, p0/z, [%[a], #7, mul vl]\n\t"
                 "ld1d z14.d, p0/z, [%[b], #6, mul vl]\n\t"
                 "ld1d z15.d, p0/z, [%[b], #7, mul vl]\n\t"
                 "fmopa za0.d, p0/m, p0/m, z0.d, z2.d\n\t"
                 "fmopa za1.d, p0/m, p0/m, z0.d, z3.d\n\t"
                 "fmopa za2.d, p0/m, p0/m, z1.d, z2.d\n\t"
                 "fmopa za3.d, p0/m, p0/m, z1.d, z3.d\n\t"
                 "fmopa za0.d, p0/m, p0/m, z4.d, z6.d\n\t"
                 "fmopa za1.d, p0/m, p0/m, z4.d, z7.d\n\t"
                 "fmopa za2.d, p0/m, p0/m, z5.d, z6.d\n\t"
                 "fmopa za3.d, p0/m, p0/m, z5.d, z7.d\n\t"
                 "fmopa za0.d, p0/m, p0/m, z8.d, z10.d\n\t"
                 "fmopa za1.d, p0/m, p0/m, z8.d, z11.d\n\t"
                 "fmopa za2.d, p0/m, p0/m, z9.d, z10.d\n\t"
                 "fmopa za3.d, p0/m, p0/m, z9.d, z11.d\n\t"
                 "fmopa za0.d, p0/m, p0/m, z12.d, z14.d\n\t"
                 "fmopa za1.d, p0/m, p0/m, z12.d, z15.d\n\t"
                 "fmopa za2.d, p0/m, p0/m, z13.d, z14.d\n\t"
                 "fmopa za3.d, p0/m, p0/m, z13.d, z15.d\n\t"
                 "addvl %[a], %[a], #8\n\t"
                 "addvl %[b], %[b], #8\n\t"
                 "subs w16, w16, #1\n\t"
                 "b.ne 20b\n\t"
                 "21:\n\t"
                 "cbz w10, 3f\n\t"
                 "22:\n\t"
                 "ld1d z0.d, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1d z1.d, p0/z, [%[a], #1, mul vl]\n\t"
                 "ld1d z2.d, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1d z3.d, p0/z, [%[b], #1, mul vl]\n\t"
                 "fmopa za0.d, p0/m, p0/m, z0.d, z2.d\n\t"
                 "fmopa za1.d, p0/m, p0/m, z0.d, z3.d\n\t"
                 "fmopa za2.d, p0/m, p0/m, z1.d, z2.d\n\t"
                 "fmopa za3.d, p0/m, p0/m, z1.d, z3.d\n\t"
                 "addvl %[a], %[a], #2\n\t"
                 "addvl %[b], %[b], #2\n\t"
                 "subs w10, w10, #1\n\t"
                 "b.ne 22b\n\t"
                 "b 3f\n\t"
                 "50:\n\t"
                 "mov w10, %w[k]\n\t"
                 "cbz w10, 3f\n\t"
                 "cmp w14, #2\n\t"
                 "b.eq 54f\n\t"
                 "b.gt 57f\n\t"
                 "lsr w15, w10, #1\n\t"                  /* rows fit: za0/za1 take even k, za2/za3 odd k */
                 "cbz w15, 52f\n\t"
                 "51:\n\t"
                 "ld1d z0.d, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1d z2.d, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1d z3.d, p0/z, [%[b], #1, mul vl]\n\t"
                 "ld1d z4.d, p0/z, [%[a], #2, mul vl]\n\t"
                 "ld1d z6.d, p0/z, [%[b], #2, mul vl]\n\t"
                 "ld1d z7.d, p0/z, [%[b], #3, mul vl]\n\t"
                 "fmopa za0.d, p0/m, p0/m, z0.d, z2.d\n\t"
                 "fmopa za1.d, p0/m, p0/m, z0.d, z3.d\n\t"
                 "fmopa za2.d, p0/m, p0/m, z4.d, z6.d\n\t"
                 "fmopa za3.d, p0/m, p0/m, z4.d, z7.d\n\t"
                 "addvl %[a], %[a], #4\n\t"
                 "addvl %[b], %[b], #4\n\t"
                 "subs w15, w15, #1\n\t"
                 "b.ne 51b\n\t"
                 "52:\n\t"
                 "tbz w10, #0, 53f\n\t"
                 "ld1d z0.d, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1d z2.d, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1d z3.d, p0/z, [%[b], #1, mul vl]\n\t"
                 "fmopa za0.d, p0/m, p0/m, z0.d, z2.d\n\t"
                 "fmopa za1.d, p0/m, p0/m, z0.d, z3.d\n\t"
                 "addvl %[a], %[a], #2\n\t"
                 "addvl %[b], %[b], #2\n\t"
                 "53:\n\t"                               /* za0 += za2, za1 += za3 */
                 "mov w12, #0\n\t"
                 "60:\n\t"
                 "mova z0.d, p0/m, za0v.d[w12, 0]\n\t"
                 "mova z1.d, p0/m, za2v.d[w12, 0]\n\t"
                 "fadd z0.d, p0/m, z0.d, z1.d\n\t"
                 "mova za0v.d[w12, 0], p0/m, z0.d\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 60b\n\t"
                 "cbz x8, 3f\n\t"
                 "mov w12, #0\n\t"
                 "61:\n\t"
                 "mova z0.d, p0/m, za1v.d[w12, 0]\n\t"
                 "mova z1.d, p0/m, za3v.d[w12, 0]\n\t"
                 "fadd z0.d, p0/m, z0.d, z1.d\n\t"
                 "mova za1v.d[w12, 0], p0/m, z0.d\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w8\n\t"
                 "b.ne 61b\n\t"
                 "b 3f\n\t"
                 "54:\n\t"
                 "lsr w15, w10, #1\n\t"                  /* columns fit: za0/za2 take even k, za1/za3 odd k */
                 "cbz w15, 56f\n\t"
                 "55:\n\t"
                 "ld1d z0.d, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1d z1.d, p0/z, [%[a], #1, mul vl]\n\t"
                 "ld1d z2.d, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1d z4.d, p0/z, [%[a], #2, mul vl]\n\t"
                 "ld1d z5.d, p0/z, [%[a], #3, mul vl]\n\t"
                 "ld1d z6.d, p0/z, [%[b], #2, mul vl]\n\t"
                 "fmopa za0.d, p0/m, p0/m, z0.d, z2.d\n\t"
                 "fmopa za2.d, p0/m, p0/m, z1.d, z2.d\n\t"
                 "fmopa za1.d, p0/m, p0/m, z4.d, z6.d\n\t"
                 "fmopa za3.d, p0/m, p0/m, z5.d, z6.d\n\t"
                 "addvl %[a], %[a], #4\n\t"
                 "addvl %[b], %[b], #4\n\t"
                 "subs w15, w15, #1\n\t"
                 "b.ne 55b\n\t"
                 "56:\n\t"
                 "tbz w10, #0, 59f\n\t"
                 "ld1d z0.d, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1d z1.d, p0/z, [%[a], #1, mul vl]\n\t"
                 "ld1d z2.d, p0/z, [%[b], #0, mul vl]\n\t"
                 "fmopa za0.d, p0/m, p0/m, z0.d, z2.d\n\t"
                 "fmopa za2.d, p0/m, p0/m, z1.d, z2.d\n\t"
                 "addvl %[a], %[a], #2\n\t"
                 "addvl %[b], %[b], #2\n\t"
                 "59:\n\t"                               /* za0 += za1, za2 += za3 */
                 "mov w12, #0\n\t"
                 "62:\n\t"
                 "mova z0.d, p0/m, za0v.d[w12, 0]\n\t"
                 "mova z1.d, p0/m, za1v.d[w12, 0]\n\t"
                 "fadd z0.d, p0/m, z0.d, z1.d\n\t"
                 "mova za0v.d[w12, 0], p0/m, z0.d\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 62b\n\t"
                 "mov w12, #0\n\t"
                 "63:\n\t"
                 "mova z0.d, p0/m, za2v.d[w12, 0]\n\t"
                 "mova z1.d, p0/m, za3v.d[w12, 0]\n\t"
                 "fadd z0.d, p0/m, z0.d, z1.d\n\t"
                 "mova za2v.d[w12, 0], p0/m, z0.d\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 63b\n\t"
                 "b 3f\n\t"
                 "57:\n\t"
                 "lsr w15, w10, #2\n\t"                  /* both fit: za0 .. za3 take k modulo 4 */
                 "cbz w15, 65f\n\t"
                 "58:\n\t"
                 "ld1d z0.d, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1d z2.d, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1d z4.d, p0/z, [%[a], #2, mul vl]\n\t"
                 "ld1d z6.d, p0/z, [%[b], #2, mul vl]\n\t"
                 "ld1d z8.d, p0/z, [%[a], #4, mul vl]\n\t"
                 "ld1d z10.d, p0/z, [%[b], #4, mul vl]\n\t"
                 "ld1d z12.d, p0/z, [%[a], #6, mul vl]\n\t"
                 "ld1d z14.d, p0/z, [%[b], #6, mul vl]\n\t"
                 "fmopa za0.d, p0/m, p0/m, z0.d, z2.d\n\t"
                 "fmopa za1.d, p0/m, p0/m, z4.d, z6.d\n\t"
                 "fmopa za2.d, p0/m, p0/m, z8.d, z10.d\n\t"
                 "fmopa za3.d, p0/m, p0/m, z12.d, z14.d\n\t"
                 "addvl %[a], %[a], #8\n\t"
                 "addvl %[b], %[b], #8\n\t"
                 "subs w15, w15, #1\n\t"
                 "b.ne 58b\n\t"
                 "65:\n\t"
                 "ands w10, w10, #3\n\t"
                 "b.eq 67f\n\t"
                 "66:\n\t"
                 "ld1d z0.d, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1d z2.d, p0/z, [%[b], #0, mul vl]\n\t"
                 "fmopa za0.d, p0/m, p0/m, z0.d, z2.d\n\t"
                 "addvl %[a], %[a], #2\n\t"
                 "addvl %[b], %[b], #2\n\t"
                 "subs w10, w10, #1\n\t"
                 "b.ne 66b\n\t"
                 "67:\n\t"                               /* za0 += za1 + za2 + za3 */
                 "mov w12, #0\n\t"
                 "68:\n\t"
                 "mova z0.d, p0/m, za0v.d[w12, 0]\n\t"
                 "mova z1.d, p0/m, za1v.d[w12, 0]\n\t"
                 "mova z2.d, p0/m, za2v.d[w12, 0]\n\t"
                 "mova z3.d, p0/m, za3v.d[w12, 0]\n\t"
                 "fadd z0.d, p0/m, z0.d, z1.d\n\t"
                 "fadd z0.d, p0/m, z0.d, z2.d\n\t"
                 "fadd z0.d, p0/m, z0.d, z3.d\n\t"
                 "mova za0v.d[w12, 0], p0/m, z0.d\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 68b\n\t"

"3:\n\t"
                 "mov w12, #0\n\t"
                 "mov x13, %[c]\n\t"
                 "200:\n\t"
                 "st1d {za0v.d[w12, 0]}, p1, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "st1d {za2v.d[w12, 0]}, p2, [x14]\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 200b\n\t"
                 "cbz x8, 29f\n\t"
                 "mov w15, #0\n\t"
                 "201:\n\t"
                 "st1d {za1v.d[w15, 0]}, p1, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "st1d {za3v.d[w15, 0]}, p2, [x14]\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w15, w15, #1\n\t"
                 "cmp w15, w8\n\t"
                 "b.ne 201b\n\t"
                 "29:\n\t"
                 "smstop\n\t"
                 "msr fpsr, xzr\n\t"
    : [a] "+&r"(A_ptr), [b] "+&r"(B_ptr)
    : [k] "r"(current_K), [c] "r"(C_ptr), [ldc_bytes] "r"(ldc_bytes), [beta_mode] "r"(beta_mode), [beta_ptr] "r"(beta_ptr), [m] "r"(m), [n] "r"(n)
    : "x8", "x9", "x10", "x11", "x12", "x13", "x14", "x15", "x16", "memory", "cc",
       "v0", "v1", "v2", "v3", "v4", "v5", "v6", "v7", "v8", "v9",
       "v10", "v11", "v12", "v13", "v14", "v15", "v16", "v17", "v18",
       "v19", "v20", "v21", "v22", "v23", "v24", "v25", "v26", "v27",
       "v28", "v29", "v30", "v31",
       "z0", "z1", "z2", "z3", "z4", "z5", "z6", "z7", "z8", "z9",
       "z10", "z11", "z12", "z13", "z14", "z15", "z16", "z17", "z18",
       "z19", "z20", "z21", "z22", "z23", "z24", "z25", "z26", "z27",
       "z28", "z29", "z30", "z31", "p0", "p1", "p2", "p3", "p4",
       "p5", "p6", "p7", "p8", "p9", "p10", "p11", "p12", "p13", "p14", "p15" SME_ZA_CLOBBER);
}

/* Rows (and columns) of C per tile: two streaming vectors. */
static int dgemm_sme_tile_edge(void) {
    static int t;
    if (t == 0) {
        uint64_t svl;
        __asm__ volatile("rdsvl %0, #1" : "=r"(svl)); /* streaming vector length in bytes */
        t = (int)(svl / 4);
    }
    return t;
}

// ========================================================================
// VERSION 0: C = alpha * A * B + beta * C (NN)
// ========================================================================
static void dgemm_sme_NN(int M, int N, int K, double alpha, const double *A, int lda, const double *B, int ldb, double beta, double *C, int ldc)
{
    const int T = dgemm_sme_tile_edge(); /* rows (and columns) of C per tile */
#if PROFILING
    CALI_CXX_MARK_FUNCTION;
#endif
    // Hardware bypass for skipped main loops
    if (alpha == 0.0 || K == 0) {
        if (beta != 1.0) {
            for (int j = 0; j < N; ++j) {
                for (int i = 0; i < M; ++i) {
                    C[i + j * ldc] = (beta == 0.0) ? 0.0 : C[i + j * ldc] * beta;
                }
            }
        }
        return;
    }

#pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < N; j += NC) {
        /* per thread (and OpenMP task): the panels are never shared between threads */
        void *pool;
        const size_t kc = stdmin(KC, K), nb = kc * (stdmin(NC, N) + 4 * T), na = kc * (stdmin(MC, M) + 4 * T);
        double *B_pack = (double *)sme_buf_get((nb + na) * sizeof(double), &pool), *A_pack = B_pack + nb;
#if PROFILING
        CALI_MARK_BEGIN("loop_j");
#endif
        int current_N = stdmin(NC, N - j);
        int N_pad = (current_N + T - 1) & -T;

        for (int k = 0; k < K; k += KC) {
#if PROFILING
            CALI_MARK_BEGIN("loop_k");
#endif
            int current_K = stdmin(KC, K - k);
            ptrdiff_t panel_stride_B = T * (ptrdiff_t)current_K;

            // Route the beta scaling natively inside the SME Assembly
            int beta_mode = 2; // Default: K>0, directly load C
            if (k == 0) {
                if (beta == 0.0) {
                    beta_mode = 0;
                }
                else if (beta != 1.0) {
                    beta_mode = 1;
                }
            }

#if PROFILING
            CALI_MARK_BEGIN("pack_B");
#endif
#if USE_VECTORIZED_PACKING
            int N_main = current_N & -T;
            for (int jj = 0; jj < N_main; jj += T) {
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];

                for (int kk = 0; kk < current_K; ++kk) {
                    const double *__restrict B_in_ptr = &B[(j + jj) * (ptrdiff_t)ldb + k + kk];
                    double *__restrict B_out_ptr = &B_out[kk * T];

                    ptrdiff_t ldb_sz = (ptrdiff_t)ldb;

                    for (int u = 0; u < T; u += 4) { /* T is a multiple of 4 */

                        B_out_ptr[u + 0] = B_in_ptr[(u + 0) * ldb_sz];

                        B_out_ptr[u + 1] = B_in_ptr[(u + 1) * ldb_sz];

                        B_out_ptr[u + 2] = B_in_ptr[(u + 2) * ldb_sz];

                        B_out_ptr[u + 3] = B_in_ptr[(u + 3) * ldb_sz];

                    }
                }
            }
            if (N_main < current_N) {
                int jj = N_main;
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int bc = 0; bc < T; ++bc) {
                    if (jj + bc < current_N) {
                        const double *__restrict B_col = &B[(j + jj + bc) * (ptrdiff_t)ldb + k];
                        for (int kk = 0; kk < current_K; ++kk) {
                            B_out[kk * T + bc] = B_col[kk];
                        }
                    }
                    else {
                        for (int kk = 0; kk < current_K; ++kk) {
                            B_out[kk * T + bc] = 0.0;
                        }
                    }
                }
            }
#else
            int N_main = current_N & -T;
            for (int jj = 0; jj < N_main; jj += T) {
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int bc = 0; bc < T; ++bc) {
                    const double *__restrict B_col = &B[(j + jj + bc) * (ptrdiff_t)ldb + k];
                    for (int kk = 0; kk < current_K; ++kk) {
                        B_out[kk * T + bc] = B_col[kk];
                    }
                }
            }
            if (N_main < current_N) {
                int jj = N_main;
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int bc = 0; bc < T; ++bc) {
                    if (jj + bc < current_N) {
                        const double *__restrict B_col = &B[(j + jj + bc) * (ptrdiff_t)ldb + k];
                        for (int kk = 0; kk < current_K; ++kk) {
                            B_out[kk * T + bc] = B_col[kk];
                        }
                    }
                    else {
                        for (int kk = 0; kk < current_K; ++kk) {
                            B_out[kk * T + bc] = 0.0;
                        }
                    }
                }
            }
#endif
#if PROFILING
            CALI_MARK_END("pack_B");
#endif

            for (int i = 0; i < M; i += MC) {
#if PROFILING
                CALI_MARK_BEGIN("loop_i");
#endif
                int current_M = stdmin(MC, M - i);
                int M_pad = (current_M + T - 1) & -T;
                ptrdiff_t panel_stride_A = T * (ptrdiff_t)current_K;

#if PROFILING
                CALI_MARK_BEGIN("pack_A");
#endif
#if USE_VECTORIZED_PACKING
                float64x2_t valpha = vdupq_n_f64(alpha);

                int M_main = current_M & -T;
                for (int ii = 0; ii < M_main; ii += T) {
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];

                    for (int kk = 0; kk < current_K; ++kk) {
                        const double *__restrict A_col = &A[(k + kk) * (ptrdiff_t)lda + i + ii];
                        double *__restrict A_out_ptr = &A_out[kk * T];

                        // Alpha is mathematically confined here (M*K operations exact)
                        { /* T / 2 is even: four registers at a time, then a pair (a 128-bit SVL) */
                            int u = 0;
                            for (; u + 4 <= T / 2; u += 4) {
                                vst1q_f64(&A_out_ptr[2 * u], vmulq_f64(vld1q_f64(&A_col[2 * u]), valpha));
                                vst1q_f64(&A_out_ptr[2 * (u + 1)], vmulq_f64(vld1q_f64(&A_col[2 * (u + 1)]), valpha));
                                vst1q_f64(&A_out_ptr[2 * (u + 2)], vmulq_f64(vld1q_f64(&A_col[2 * (u + 2)]), valpha));
                                vst1q_f64(&A_out_ptr[2 * (u + 3)], vmulq_f64(vld1q_f64(&A_col[2 * (u + 3)]), valpha));
                            }
                            for (; u < T / 2; u += 2) {
                                vst1q_f64(&A_out_ptr[2 * u], vmulq_f64(vld1q_f64(&A_col[2 * u]), valpha));
                                vst1q_f64(&A_out_ptr[2 * (u + 1)], vmulq_f64(vld1q_f64(&A_col[2 * (u + 1)]), valpha));
                            }
                        }
                    }
                }
                if (M_main < current_M) {
                    int ii = M_main;
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        const double *__restrict A_col = &A[(k + kk) * (ptrdiff_t)lda + i + ii];
                        int br = 0;
                        for (; br < current_M - ii; ++br) {
                            A_out[kk * T + br] = A_col[br] * alpha;
                        }
                        for (; br < T; ++br) {
                            A_out[kk * T + br] = 0.0;
                        }
                    }
                }
#else
                int M_main = current_M & -T;
                for (int ii = 0; ii < M_main; ii += T) {
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        const double *__restrict A_col = &A[(k + kk) * (ptrdiff_t)lda + i + ii];
                        for (int br = 0; br < T; ++br) {
                            A_out[kk * T + br] = A_col[br] * alpha;
                        }
                    }
                }
                if (M_main < current_M) {
                    int ii = M_main;
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        const double *__restrict A_col = &A[(k + kk) * (ptrdiff_t)lda + i + ii];
                        int br = 0;
                        for (; br < current_M - ii; ++br) {
                            A_out[kk * T + br] = A_col[br] * alpha;
                        }
                        for (; br < T; ++br) {
                            A_out[kk * T + br] = 0.0;
                        }
                    }
                }
#endif
#if PROFILING
                CALI_MARK_END("pack_A");
#endif

                for (int jj = 0; jj < N_pad; jj += T) {
#if PROFILING
                    CALI_MARK_BEGIN("loop_jj");
#endif
                    int current_N_block = stdmin(T, current_N - jj);
                    double *B_ptr = &B_pack[(jj / T) * panel_stride_B];

                    for (int ii = 0; ii < M_pad; ii += T) {
#if PROFILING
                        CALI_MARK_BEGIN("loop_ii");
#endif
                        int current_M_block = stdmin(T, current_M - ii);
                        double *A_ptr = &A_pack[(ii / T) * panel_stride_A];
                        double *C_ptr = &C[(i + ii) + (j + jj) * ldc];
#if PROFILING
                        CALI_MARK_BEGIN("kernel");
#endif
                        if (current_M_block == T && current_N_block == T) {
                            dgemm_sme_compute_tile(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta);
                        }
                        else {
                            dgemm_sme_compute_tile_mn(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta, current_M_block, current_N_block);
                        }
#if PROFILING
                        CALI_MARK_END("kernel");
#endif
#if PROFILING
                        CALI_MARK_END("loop_ii");
#endif
                    }
#if PROFILING
                    CALI_MARK_END("loop_jj");
#endif
                }
#if PROFILING
                CALI_MARK_END("loop_i");
#endif
            }
#if PROFILING
            CALI_MARK_END("loop_k");
#endif
        }
#if PROFILING
        CALI_MARK_END("loop_j");
#endif
        sme_buf_put(pool);
    }
}

// ========================================================================
// VERSION 1: C = alpha * A^T * B + beta * C (TN)
// ========================================================================
static void dgemm_sme_TN(int M, int N, int K, double alpha, const double *A, int lda, const double *B, int ldb, double beta, double *C, int ldc)
{
    const int T = dgemm_sme_tile_edge(); /* rows (and columns) of C per tile */
    if (alpha == 0.0 || K == 0) {
        if (beta != 1.0) {
            for (int j = 0; j < N; ++j) {
                for (int i = 0; i < M; ++i) {
                    C[i + j * ldc] = (beta == 0.0) ? 0.0 : C[i + j * ldc] * beta;
                }
            }
        }
        return;
    }

#pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < N; j += NC) {
        /* per thread (and OpenMP task): the panels are never shared between threads */
        void *pool;
        const size_t kc = stdmin(KC, K), nb = kc * (stdmin(NC, N) + 4 * T), na = kc * (stdmin(MC, M) + 4 * T);
        double *B_pack = (double *)sme_buf_get((nb + na) * sizeof(double), &pool), *A_pack = B_pack + nb;
        int current_N = stdmin(NC, N - j);
        int N_pad = (current_N + T - 1) & -T;

        for (int k = 0; k < K; k += KC) {
            int current_K = stdmin(KC, K - k);
            ptrdiff_t panel_stride_B = T * (ptrdiff_t)current_K;

            int beta_mode = 2;
            if (k == 0) {
                if (beta == 0.0) {
                    beta_mode = 0;
                }
                else if (beta != 1.0) {
                    beta_mode = 1;
                }
            }

#if USE_VECTORIZED_PACKING
            int N_main = current_N & -T;
            for (int jj = 0; jj < N_main; jj += T) {
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];

                for (int kk = 0; kk < current_K; ++kk) {
                    const double *__restrict B_in_ptr = &B[(j + jj) * (ptrdiff_t)ldb + k + kk];
                    double *__restrict B_out_ptr = &B_out[kk * T];

                    ptrdiff_t ldb_sz = (ptrdiff_t)ldb;

                    for (int u = 0; u < T; u += 4) { /* T is a multiple of 4 */

                        B_out_ptr[u + 0] = B_in_ptr[(u + 0) * ldb_sz];

                        B_out_ptr[u + 1] = B_in_ptr[(u + 1) * ldb_sz];

                        B_out_ptr[u + 2] = B_in_ptr[(u + 2) * ldb_sz];

                        B_out_ptr[u + 3] = B_in_ptr[(u + 3) * ldb_sz];

                    }
                }
            }
            if (N_main < current_N) {
                int jj = N_main;
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int bc = 0; bc < T; ++bc) {
                    if (jj + bc < current_N) {
                        const double *__restrict B_col = &B[(j + jj + bc) * (ptrdiff_t)ldb + k];
                        for (int kk = 0; kk < current_K; ++kk) {
                            B_out[kk * T + bc] = B_col[kk];
                        }
                    }
                    else {
                        for (int kk = 0; kk < current_K; ++kk) {
                            B_out[kk * T + bc] = 0.0;
                        }
                    }
                }
            }
#else
            int N_main = current_N & -T;
            for (int jj = 0; jj < N_main; jj += T) {
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int bc = 0; bc < T; ++bc) {
                    const double *__restrict B_col = &B[(j + jj + bc) * (ptrdiff_t)ldb + k];
                    for (int kk = 0; kk < current_K; ++kk) {
                        B_out[kk * T + bc] = B_col[kk];
                    }
                }
            }
            if (N_main < current_N) {
                int jj = N_main;
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int bc = 0; bc < T; ++bc) {
                    if (jj + bc < current_N) {
                        const double *__restrict B_col = &B[(j + jj + bc) * (ptrdiff_t)ldb + k];
                        for (int kk = 0; kk < current_K; ++kk) {
                            B_out[kk * T + bc] = B_col[kk];
                        }
                    }
                    else {
                        for (int kk = 0; kk < current_K; ++kk) {
                            B_out[kk * T + bc] = 0.0;
                        }
                    }
                }
            }
#endif

            for (int i = 0; i < M; i += MC) {
                int current_M = stdmin(MC, M - i);
                int M_pad = (current_M + T - 1) & -T;
                ptrdiff_t panel_stride_A = T * (ptrdiff_t)current_K;

#if USE_VECTORIZED_PACKING
                int M_main = current_M & -T;
                for (int ii = 0; ii < M_main; ii += T) {
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        const double *__restrict A_in_ptr = &A[(i + ii) * (ptrdiff_t)lda + k + kk];
                        double *__restrict A_out_ptr = &A_out[kk * T];
                        ptrdiff_t lda_sz = (ptrdiff_t)lda;

                        for (int u = 0; u < T; u += 4) { /* T is a multiple of 4 */

                            A_out_ptr[u + 0] = A_in_ptr[(u + 0) * lda_sz] * alpha;

                            A_out_ptr[u + 1] = A_in_ptr[(u + 1) * lda_sz] * alpha;

                            A_out_ptr[u + 2] = A_in_ptr[(u + 2) * lda_sz] * alpha;

                            A_out_ptr[u + 3] = A_in_ptr[(u + 3) * lda_sz] * alpha;

                        }
                    }
                }
                if (M_main < current_M) {
                    int ii = M_main;
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int br = 0; br < T; ++br) {
                        if (ii + br < current_M) {
                            const double *__restrict A_row = &A[(i + ii + br) * (ptrdiff_t)lda + k];
                            for (int kk = 0; kk < current_K; ++kk) {
                                A_out[kk * T + br] = A_row[kk] * alpha;
                            }
                        }
                        else {
                            for (int kk = 0; kk < current_K; ++kk) {
                                A_out[kk * T + br] = 0.0;
                            }
                        }
                    }
                }
#else
                int M_main = current_M & -T;
                for (int ii = 0; ii < M_main; ii += T) {
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int br = 0; br < T; ++br) {
                        const double *__restrict A_row = &A[(i + ii + br) * (ptrdiff_t)lda + k];
                        for (int kk = 0; kk < current_K; ++kk) {
                            A_out[kk * T + br] = A_row[kk] * alpha;
                        }
                    }
                }
                if (M_main < current_M) {
                    int ii = M_main;
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int br = 0; br < T; ++br) {
                        if (ii + br < current_M) {
                            const double *__restrict A_row = &A[(i + ii + br) * (ptrdiff_t)lda + k];
                            for (int kk = 0; kk < current_K; ++kk) {
                                A_out[kk * T + br] = A_row[kk] * alpha;
                            }
                        }
                        else {
                            for (int kk = 0; kk < current_K; ++kk) {
                                A_out[kk * T + br] = 0.0;
                            }
                        }
                    }
                }
#endif

                for (int jj = 0; jj < N_pad; jj += T) {
                    int current_N_block = stdmin(T, current_N - jj);
                    double *B_ptr = &B_pack[(jj / T) * panel_stride_B];

                    for (int ii = 0; ii < M_pad; ii += T) {
                        int current_M_block = stdmin(T, current_M - ii);
                        double *A_ptr = &A_pack[(ii / T) * panel_stride_A];
                        double *C_ptr = &C[(i + ii) + (j + jj) * ldc];

                        if (current_M_block == T && current_N_block == T) {
                            dgemm_sme_compute_tile(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta);
                        }
                        else {
                            dgemm_sme_compute_tile_mn(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta, current_M_block, current_N_block);
                        }
                    }
                }
            }
        }
        sme_buf_put(pool);
    }
}

// ========================================================================
// VERSION 2: C = alpha * A * B^T + beta * C (NT)
// ========================================================================
static void dgemm_sme_NT(int M, int N, int K, double alpha, const double *A, int lda, const double *B, int ldb, double beta, double *C, int ldc)
{
    const int T = dgemm_sme_tile_edge(); /* rows (and columns) of C per tile */
    if (alpha == 0.0 || K == 0) {
        if (beta != 1.0) {
            for (int j = 0; j < N; ++j) {
                for (int i = 0; i < M; ++i) {
                    C[i + j * ldc] = (beta == 0.0) ? 0.0 : C[i + j * ldc] * beta;
                }
            }
        }
        return;
    }

#pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < N; j += NC) {
        /* per thread (and OpenMP task): the panels are never shared between threads */
        void *pool;
        const size_t kc = stdmin(KC, K), nb = kc * (stdmin(NC, N) + 4 * T), na = kc * (stdmin(MC, M) + 4 * T);
        double *B_pack = (double *)sme_buf_get((nb + na) * sizeof(double), &pool), *A_pack = B_pack + nb;
        int current_N = stdmin(NC, N - j);
        int N_pad = (current_N + T - 1) & -T;

        for (int k = 0; k < K; k += KC) {
            int current_K = stdmin(KC, K - k);
            ptrdiff_t panel_stride_B = T * (ptrdiff_t)current_K;

            int beta_mode = 2;
            if (k == 0) {
                if (beta == 0.0) {
                    beta_mode = 0;
                }
                else if (beta != 1.0) {
                    beta_mode = 1;
                }
            }

#if USE_VECTORIZED_PACKING
            int N_main = current_N & -T;
            for (int jj = 0; jj < N_main; jj += T) {
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];

                for (int kk = 0; kk < current_K; ++kk) {
                    const double *__restrict B_col = &B[(k + kk) * (ptrdiff_t)ldb + j + jj];
                    double *__restrict B_out_ptr = &B_out[kk * T];
                    { /* T / 2 is even: four registers at a time, then a pair (a 128-bit SVL) */
                        int u = 0;
                        for (; u + 4 <= T / 2; u += 4) {
                            vst1q_f64(&B_out_ptr[2 * u], vld1q_f64(&B_col[2 * u]));
                            vst1q_f64(&B_out_ptr[2 * (u + 1)], vld1q_f64(&B_col[2 * (u + 1)]));
                            vst1q_f64(&B_out_ptr[2 * (u + 2)], vld1q_f64(&B_col[2 * (u + 2)]));
                            vst1q_f64(&B_out_ptr[2 * (u + 3)], vld1q_f64(&B_col[2 * (u + 3)]));
                        }
                        for (; u < T / 2; u += 2) {
                            vst1q_f64(&B_out_ptr[2 * u], vld1q_f64(&B_col[2 * u]));
                            vst1q_f64(&B_out_ptr[2 * (u + 1)], vld1q_f64(&B_col[2 * (u + 1)]));
                        }
                    }
                }
            }
            if (N_main < current_N) {
                int jj = N_main;
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    const double *__restrict B_row = &B[(k + kk) * (ptrdiff_t)ldb + j + jj];
                    int bc = 0;
                    for (; bc < current_N - jj; ++bc) {
                        B_out[kk * T + bc] = B_row[bc];
                    }
                    for (; bc < T; ++bc) {
                        B_out[kk * T + bc] = 0.0;
                    }
                }
            }
#else
            int N_main = current_N & -T;
            for (int jj = 0; jj < N_main; jj += T) {
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    const double *__restrict B_row = &B[(k + kk) * (ptrdiff_t)ldb + j + jj];
                    for (int bc = 0; bc < T; ++bc) {
                        B_out[kk * T + bc] = B_row[bc];
                    }
                }
            }
            if (N_main < current_N) {
                int jj = N_main;
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    const double *__restrict B_row = &B[(k + kk) * (ptrdiff_t)ldb + j + jj];
                    int bc = 0;
                    for (; bc < current_N - jj; ++bc) {
                        B_out[kk * T + bc] = B_row[bc];
                    }
                    for (; bc < T; ++bc) {
                        B_out[kk * T + bc] = 0.0;
                    }
                }
            }
#endif

            for (int i = 0; i < M; i += MC) {
                int current_M = stdmin(MC, M - i);
                int M_pad = (current_M + T - 1) & -T;
                ptrdiff_t panel_stride_A = T * (ptrdiff_t)current_K;

#if USE_VECTORIZED_PACKING
                float64x2_t valpha = vdupq_n_f64(alpha);

                int M_main = current_M & -T;
                for (int ii = 0; ii < M_main; ii += T) {
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];

                    for (int kk = 0; kk < current_K; ++kk) {
                        const double *__restrict A_col = &A[(k + kk) * (ptrdiff_t)lda + i + ii];
                        double *__restrict A_out_ptr = &A_out[kk * T];
                        { /* T / 2 is even: four registers at a time, then a pair (a 128-bit SVL) */
                            int u = 0;
                            for (; u + 4 <= T / 2; u += 4) {
                                vst1q_f64(&A_out_ptr[2 * u], vmulq_f64(vld1q_f64(&A_col[2 * u]), valpha));
                                vst1q_f64(&A_out_ptr[2 * (u + 1)], vmulq_f64(vld1q_f64(&A_col[2 * (u + 1)]), valpha));
                                vst1q_f64(&A_out_ptr[2 * (u + 2)], vmulq_f64(vld1q_f64(&A_col[2 * (u + 2)]), valpha));
                                vst1q_f64(&A_out_ptr[2 * (u + 3)], vmulq_f64(vld1q_f64(&A_col[2 * (u + 3)]), valpha));
                            }
                            for (; u < T / 2; u += 2) {
                                vst1q_f64(&A_out_ptr[2 * u], vmulq_f64(vld1q_f64(&A_col[2 * u]), valpha));
                                vst1q_f64(&A_out_ptr[2 * (u + 1)], vmulq_f64(vld1q_f64(&A_col[2 * (u + 1)]), valpha));
                            }
                        }
                    }
                }
                if (M_main < current_M) {
                    int ii = M_main;
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        const double *__restrict A_col = &A[(k + kk) * (ptrdiff_t)lda + i + ii];
                        int br = 0;
                        for (; br < current_M - ii; ++br) {
                            A_out[kk * T + br] = A_col[br] * alpha;
                        }
                        for (; br < T; ++br) {
                            A_out[kk * T + br] = 0.0;
                        }
                    }
                }
#else
                int M_main = current_M & -T;
                for (int ii = 0; ii < M_main; ii += T) {
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        const double *__restrict A_col = &A[(k + kk) * (ptrdiff_t)lda + i + ii];
                        for (int br = 0; br < T; ++br) {
                            A_out[kk * T + br] = A_col[br] * alpha;
                        }
                    }
                }
                if (M_main < current_M) {
                    int ii = M_main;
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        const double *__restrict A_col = &A[(k + kk) * (ptrdiff_t)lda + i + ii];
                        int br = 0;
                        for (; br < current_M - ii; ++br) {
                            A_out[kk * T + br] = A_col[br] * alpha;
                        }
                        for (; br < T; ++br) {
                            A_out[kk * T + br] = 0.0;
                        }
                    }
                }
#endif

                for (int jj = 0; jj < N_pad; jj += T) {
                    int current_N_block = stdmin(T, current_N - jj);
                    double *B_ptr = &B_pack[(jj / T) * panel_stride_B];

                    for (int ii = 0; ii < M_pad; ii += T) {
                        int current_M_block = stdmin(T, current_M - ii);
                        double *A_ptr = &A_pack[(ii / T) * panel_stride_A];
                        double *C_ptr = &C[(i + ii) + (j + jj) * ldc];

                        if (current_M_block == T && current_N_block == T) {
                            dgemm_sme_compute_tile(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta);
                        }
                        else {
                            dgemm_sme_compute_tile_mn(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta, current_M_block, current_N_block);
                        }
                    }
                }
            }
        }
        sme_buf_put(pool);
    }
}

// ========================================================================
// VERSION 3: C = alpha * A^T * B^T + beta * C (TT)
// ========================================================================
static void dgemm_sme_TT(int M, int N, int K, double alpha, const double *A, int lda, const double *B, int ldb, double beta, double *C, int ldc)
{
    const int T = dgemm_sme_tile_edge(); /* rows (and columns) of C per tile */
    if (alpha == 0.0 || K == 0) {
        if (beta != 1.0) {
            for (int j = 0; j < N; ++j) {
                for (int i = 0; i < M; ++i) {
                    C[i + j * ldc] = (beta == 0.0) ? 0.0 : C[i + j * ldc] * beta;
                }
            }
        }
        return;
    }

#pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < N; j += NC) {
        /* per thread (and OpenMP task): the panels are never shared between threads */
        void *pool;
        const size_t kc = stdmin(KC, K), nb = kc * (stdmin(NC, N) + 4 * T), na = kc * (stdmin(MC, M) + 4 * T);
        double *B_pack = (double *)sme_buf_get((nb + na) * sizeof(double), &pool), *A_pack = B_pack + nb;
        int current_N = stdmin(NC, N - j);
        int N_pad = (current_N + T - 1) & -T;

        for (int k = 0; k < K; k += KC) {
            int current_K = stdmin(KC, K - k);
            ptrdiff_t panel_stride_B = T * (ptrdiff_t)current_K;

            int beta_mode = 2;
            if (k == 0) {
                if (beta == 0.0) {
                    beta_mode = 0;
                }
                else if (beta != 1.0) {
                    beta_mode = 1;
                }
            }

#if USE_VECTORIZED_PACKING
            int N_main = current_N & -T;
            for (int jj = 0; jj < N_main; jj += T) {
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];

                for (int kk = 0; kk < current_K; ++kk) {
                    const double *__restrict B_col = &B[(k + kk) * (ptrdiff_t)ldb + j + jj];
                    double *__restrict B_out_ptr = &B_out[kk * T];
                    { /* T / 2 is even: four registers at a time, then a pair (a 128-bit SVL) */
                        int u = 0;
                        for (; u + 4 <= T / 2; u += 4) {
                            vst1q_f64(&B_out_ptr[2 * u], vld1q_f64(&B_col[2 * u]));
                            vst1q_f64(&B_out_ptr[2 * (u + 1)], vld1q_f64(&B_col[2 * (u + 1)]));
                            vst1q_f64(&B_out_ptr[2 * (u + 2)], vld1q_f64(&B_col[2 * (u + 2)]));
                            vst1q_f64(&B_out_ptr[2 * (u + 3)], vld1q_f64(&B_col[2 * (u + 3)]));
                        }
                        for (; u < T / 2; u += 2) {
                            vst1q_f64(&B_out_ptr[2 * u], vld1q_f64(&B_col[2 * u]));
                            vst1q_f64(&B_out_ptr[2 * (u + 1)], vld1q_f64(&B_col[2 * (u + 1)]));
                        }
                    }
                }
            }
            if (N_main < current_N) {
                int jj = N_main;
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    const double *__restrict B_row = &B[(k + kk) * (ptrdiff_t)ldb + j + jj];
                    int bc = 0;
                    for (; bc < current_N - jj; ++bc) {
                        B_out[kk * T + bc] = B_row[bc];
                    }
                    for (; bc < T; ++bc) {
                        B_out[kk * T + bc] = 0.0;
                    }
                }
            }
#else
            int N_main = current_N & -T;
            for (int jj = 0; jj < N_main; jj += T) {
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    const double *__restrict B_row = &B[(k + kk) * (ptrdiff_t)ldb + j + jj];
                    for (int bc = 0; bc < T; ++bc) {
                        B_out[kk * T + bc] = B_row[bc];
                    }
                }
            }
            if (N_main < current_N) {
                int jj = N_main;
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    const double *__restrict B_row = &B[(k + kk) * (ptrdiff_t)ldb + j + jj];
                    int bc = 0;
                    for (; bc < current_N - jj; ++bc) {
                        B_out[kk * T + bc] = B_row[bc];
                    }
                    for (; bc < T; ++bc) {
                        B_out[kk * T + bc] = 0.0;
                    }
                }
            }
#endif

            for (int i = 0; i < M; i += MC) {
                int current_M = stdmin(MC, M - i);
                int M_pad = (current_M + T - 1) & -T;
                ptrdiff_t panel_stride_A = T * (ptrdiff_t)current_K;

#if USE_VECTORIZED_PACKING
                int M_main = current_M & -T;
                for (int ii = 0; ii < M_main; ii += T) {
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        const double *__restrict A_in_ptr = &A[(i + ii) * (ptrdiff_t)lda + k + kk];
                        double *__restrict A_out_ptr = &A_out[kk * T];
                        ptrdiff_t lda_sz = (ptrdiff_t)lda;

                        for (int u = 0; u < T; u += 4) { /* T is a multiple of 4 */

                            A_out_ptr[u + 0] = A_in_ptr[(u + 0) * lda_sz] * alpha;

                            A_out_ptr[u + 1] = A_in_ptr[(u + 1) * lda_sz] * alpha;

                            A_out_ptr[u + 2] = A_in_ptr[(u + 2) * lda_sz] * alpha;

                            A_out_ptr[u + 3] = A_in_ptr[(u + 3) * lda_sz] * alpha;

                        }
                    }
                }
                if (M_main < current_M) {
                    int ii = M_main;
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int br = 0; br < T; ++br) {
                        if (ii + br < current_M) {
                            const double *__restrict A_row = &A[(i + ii + br) * (ptrdiff_t)lda + k];
                            for (int kk = 0; kk < current_K; ++kk) {
                                A_out[kk * T + br] = A_row[kk] * alpha;
                            }
                        }
                        else {
                            for (int kk = 0; kk < current_K; ++kk) {
                                A_out[kk * T + br] = 0.0;
                            }
                        }
                    }
                }
#else
                int M_main = current_M & -T;
                for (int ii = 0; ii < M_main; ii += T) {
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int br = 0; br < T; ++br) {
                        const double *__restrict A_row = &A[(i + ii + br) * (ptrdiff_t)lda + k];
                        for (int kk = 0; kk < current_K; ++kk) {
                            A_out[kk * T + br] = A_row[kk] * alpha;
                        }
                    }
                }
                if (M_main < current_M) {
                    int ii = M_main;
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int br = 0; br < T; ++br) {
                        if (ii + br < current_M) {
                            const double *__restrict A_row = &A[(i + ii + br) * (ptrdiff_t)lda + k];
                            for (int kk = 0; kk < current_K; ++kk) {
                                A_out[kk * T + br] = A_row[kk] * alpha;
                            }
                        }
                        else {
                            for (int kk = 0; kk < current_K; ++kk) {
                                A_out[kk * T + br] = 0.0;
                            }
                        }
                    }
                }
#endif

                for (int jj = 0; jj < N_pad; jj += T) {
                    int current_N_block = stdmin(T, current_N - jj);
                    double *B_ptr = &B_pack[(jj / T) * panel_stride_B];

                    for (int ii = 0; ii < M_pad; ii += T) {
                        int current_M_block = stdmin(T, current_M - ii);
                        double *A_ptr = &A_pack[(ii / T) * panel_stride_A];
                        double *C_ptr = &C[(i + ii) + (j + jj) * ldc];

                        if (current_M_block == T && current_N_block == T) {
                            dgemm_sme_compute_tile(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta);
                        }
                        else {
                            dgemm_sme_compute_tile_mn(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta, current_M_block, current_N_block);
                        }
                    }
                }
            }
        }
        sme_buf_put(pool);
    }
}

// ========================================================================
// WRAPPER: BLAS ABI Compatible dgemm
// ========================================================================
void CNAME(const char *transa, const char *transb, const BLASLONG m, const BLASLONG n, const BLASLONG k, const double *alpha, const double *a, const BLASLONG lda, const double *b, const BLASLONG ldb, const double *beta, double *c, const BLASLONG ldc)
{
    bool trans_a = (*transa == 'T' || *transa == 't' || *transa == 'C' || *transa == 'c');
    bool trans_b = (*transb == 'T' || *transb == 't' || *transb == 'C' || *transb == 'c');
#if defined(HAVE_SME2_GEMM)
    if (s2_usable() && S2_FITS(m, n, k)) {
        s2_gemm(trans_a, trans_b, m, n, k, *alpha, a, lda, b, ldb, *beta, c, ldc);
        return;
    }
#endif
    SME_KEEP_FPSR;
    if (!trans_a && !trans_b) {
        dgemm_sme_NN(m, n, k, *alpha, a, lda, b, ldb, *beta, c, ldc);
    }
    else if (trans_a && !trans_b) {
        dgemm_sme_TN(m, n, k, *alpha, a, lda, b, ldb, *beta, c, ldc);
    }
    else if (!trans_a && trans_b) {
        dgemm_sme_NT(m, n, k, *alpha, a, lda, b, ldb, *beta, c, ldc);
    }
    else {
        dgemm_sme_TT(m, n, k, *alpha, a, lda, b, ldb, *beta, c, ldc);
    }
}
