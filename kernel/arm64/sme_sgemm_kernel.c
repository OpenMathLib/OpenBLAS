//#include <algorithm>
#include <arm_neon.h>
//#include <cstddef>
#include <stddef.h>
#include <stdalign.h>
#include <stdbool.h>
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

#define MC 512
#define KC 1024
#define NC 2048

static inline void sgemm_sme_compute_tile(blasint current_K, const float *A_ptr, const float *B_ptr, float *C_ptr, size_t ldc, blasint beta_mode, const float *beta_ptr)
{
    size_t ldc_bytes = ldc * sizeof(float);

    asm volatile("smstart\n\t"
    "cntw x9\n\t" /* rows of a ZA tile */
		 "ptrue p0.s\n\t"
                 "cmp %w[beta_mode], #0\n\t"
                 "b.eq 10f\n\t"
                 "cmp %w[beta_mode], #1\n\t"
                 "b.eq 11f\n\t"
                 "b 12f\n\t"

                 "10:\n\t"
                 "zero {za}\n\t"
                 "b 19f\n\t"

                 "11:\n\t"
                 "ld1rw z31.s, p0/z, [%[beta_ptr]]\n\t"
                 "mov w12, #0\n\t"
                 "mov x13, %[c]\n\t"
                 "110:\n\t"
                 "ld1w z0.s, p0/z, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "ld1w z1.s, p0/z, [x14]\n\t"
                 "fmul z0.s, p0/m, z0.s, z31.s\n\t"
                 "fmul z1.s, p0/m, z1.s, z31.s\n\t"
                 "mova za0v.s[w12, 0], p0/m, z0.s\n\t"
                 "mova za2v.s[w12, 0], p0/m, z1.s\n\t" // FIXED: za2 (Bottom-Left)
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w9\n\t"
                 "b.ne 110b\n\t"

                 "mov w15, #0\n\t"
                 "111:\n\t"
                 "ld1w z0.s, p0/z, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "ld1w z1.s, p0/z, [x14]\n\t"
                 "fmul z0.s, p0/m, z0.s, z31.s\n\t"
                 "fmul z1.s, p0/m, z1.s, z31.s\n\t"
                 "mova za1v.s[w15, 0], p0/m, z0.s\n\t" // FIXED: za1 (Top-Right)
                 "mova za3v.s[w15, 0], p0/m, z1.s\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w15, w15, #1\n\t"
                 "cmp w15, w9\n\t"
                 "b.ne 111b\n\t"
                 "b 19f\n\t"

                 "12:\n\t"
                 "mov w12, #0\n\t"
                 "mov x13, %[c]\n\t"
                 "100:\n\t"
                 "ld1w {za0v.s[w12, 0]}, p0/z, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "ld1w {za2v.s[w12, 0]}, p0/z, [x14]\n\t" // FIXED: za2
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w9\n\t"
                 "b.ne 100b\n\t"

                 "mov w15, #0\n\t"
                 "101:\n\t"
                 "ld1w {za1v.s[w15, 0]}, p0/z, [x13]\n\t" // FIXED: za1
                 "addvl x14, x13, #1\n\t"
                 "ld1w {za3v.s[w15, 0]}, p0/z, [x14]\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w15, w15, #1\n\t"
                 "cmp w15, w9\n\t"
                 "b.ne 101b\n\t"

                 "19:\n\t"
                 "mov w10, %w[k]\n\t"
                 "cbz w10, 3f\n\t"
                 "11:\n\t"
                 "ld1w z0.s, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1w z1.s, p0/z, [%[a], #1, mul vl]\n\t"
                 "ld1w z2.s, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1w z3.s, p0/z, [%[b], #1, mul vl]\n\t"
                 "fmopa za0.s, p0/m, p0/m, z0.s, z2.s\n\t"
                 "fmopa za1.s, p0/m, p0/m, z0.s, z3.s\n\t"
                 "fmopa za2.s, p0/m, p0/m, z1.s, z2.s\n\t"
                 "fmopa za3.s, p0/m, p0/m, z1.s, z3.s\n\t"
                 "addvl %[a], %[a], #2\n\t"
                 "addvl %[b], %[b], #2\n\t"
                 "subs w10, w10, #1\n\t"
                 "b.ne 11b\n\t"

                 "3:\n\t"
                 "mov w12, #0\n\t"
                 "mov x13, %[c]\n\t"
                 "200:\n\t"
                 "st1w {za0v.s[w12, 0]}, p0, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "st1w {za2v.s[w12, 0]}, p0, [x14]\n\t" // FIXED: za2
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w9\n\t"
                 "b.ne 200b\n\t"

                 "mov w15, #0\n\t"
                 "201:\n\t"
                 "st1w {za1v.s[w15, 0]}, p0, [x13]\n\t" // FIXED: za1
                 "addvl x14, x13, #1\n\t"
                 "st1w {za3v.s[w15, 0]}, p0, [x14]\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w15, w15, #1\n\t"
                 "cmp w15, w9\n\t"
                 "b.ne 201b\n\t"
		 "smstop\n\t"
		"msr fpsr, xzr\n\t"
    : [a] "+&r"(A_ptr), [b] "+&r"(B_ptr)
    : [k] "r"(current_K), [c] "r"(C_ptr), [ldc_bytes] "r"(ldc_bytes), [beta_mode] "r"(beta_mode), [beta_ptr] "r"(beta_ptr)
    : "x9", "x10", "x12", "x13", "x14", "x15", "memory", "cc",
                         "v0", "v1", "v2", "v3", "v4", "v5", "v6", "v7",
                         "v8", "v9", "v10", "v11", "v12", "v13", "v14", "v15",
                         "v16", "v17", "v18", "v19", "v20", "v21", "v22", "v23",
                         "v24", "v25", "v26", "v27", "v28", "v29", "v30", "v31",
                         "z0", "z1", "z2", "z3", "z4", "z5", "z6", "z7",
                         "z8", "z9", "z10", "z11", "z12", "z13", "z14", "z15",
                         "z16", "z17", "z18", "z19", "z20", "z21", "z22", "z23",
                         "z24", "z25", "z26", "z27", "z28", "z29", "z30", "z31",
      			 "p0", "p1", "p2", "p3", "p4", "p5", "p6", "p7",
                         "p8", "p9", "p10", "p11", "p12", "p13", "p14", "p15" SME_ZA_CLOBBER);


}

/* A tile of m (<= 2 VL) rows and n (<= 2 VL) columns of C, read and written in place:
   predicated rows (whilelt), columns bounded by the slice loops. */
static inline void sgemm_sme_compute_tile_mn(blasint current_K, const float *A_ptr, const float *B_ptr, float *C_ptr, size_t ldc, blasint beta_mode, const float *beta_ptr, int64_t m, int64_t n)
{
    size_t ldc_bytes = ldc * sizeof(float);

    asm volatile("smstart\n\t"
                 "cntw x9\n\t"                       /* rows (and columns) of a ZA tile */
                 "ptrue p0.s\n\t"
                 "whilelt p1.s, xzr, %[m]\n\t"      /* rows 0 .. VL-1 that exist */
                 "whilelt p2.s, x9, %[m]\n\t"       /* rows VL .. 2VL-1 that exist */
                 "cmp %[n], x9\n\t"
                 "csel x11, %[n], x9, lt\n\t"           /* columns in za0/za2: min(n, VL) >= 1 */
                 "sub x8, %[n], x11\n\t"                /* columns in za1/za3 */
                 "zero {za}\n\t"
                 "cmp %w[beta_mode], #0\n\t"
                 "b.eq 19f\n\t"
                 "mov x13, %[c]\n\t"
                 "cmp %w[beta_mode], #1\n\t"
                 "b.ne 12f\n\t"

                 "ld1rw z31.s, p0/z, [%[beta_ptr]]\n\t"
                 "mov w12, #0\n\t"
                 "110:\n\t"
                 "ld1w z0.s, p1/z, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "ld1w z1.s, p2/z, [x14]\n\t"
                 "fmul z0.s, p0/m, z0.s, z31.s\n\t"
                 "fmul z1.s, p0/m, z1.s, z31.s\n\t"
                 "mova za0v.s[w12, 0], p0/m, z0.s\n\t"
                 "mova za2v.s[w12, 0], p0/m, z1.s\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 110b\n\t"
                 "cbz x8, 19f\n\t"
                 "mov w15, #0\n\t"
                 "111:\n\t"
                 "ld1w z0.s, p1/z, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "ld1w z1.s, p2/z, [x14]\n\t"
                 "fmul z0.s, p0/m, z0.s, z31.s\n\t"
                 "fmul z1.s, p0/m, z1.s, z31.s\n\t"
                 "mova za1v.s[w15, 0], p0/m, z0.s\n\t"
                 "mova za3v.s[w15, 0], p0/m, z1.s\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w15, w15, #1\n\t"
                 "cmp w15, w8\n\t"
                 "b.ne 111b\n\t"
                 "b 19f\n\t"

                 "12:\n\t"
                 "mov w12, #0\n\t"
                 "100:\n\t"
                 "ld1w {za0v.s[w12, 0]}, p1/z, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "ld1w {za2v.s[w12, 0]}, p2/z, [x14]\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 100b\n\t"
                 "cbz x8, 19f\n\t"
                 "mov w15, #0\n\t"
                 "101:\n\t"
                 "ld1w {za1v.s[w15, 0]}, p1/z, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "ld1w {za3v.s[w15, 0]}, p2/z, [x14]\n\t"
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
                 "cbz w10, 3f\n\t"
                 "20:\n\t"
                 "ld1w z0.s, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1w z1.s, p0/z, [%[a], #1, mul vl]\n\t"
                 "ld1w z2.s, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1w z3.s, p0/z, [%[b], #1, mul vl]\n\t"
                 "fmopa za0.s, p0/m, p0/m, z0.s, z2.s\n\t"
                 "fmopa za1.s, p0/m, p0/m, z0.s, z3.s\n\t"
                 "fmopa za2.s, p0/m, p0/m, z1.s, z2.s\n\t"
                 "fmopa za3.s, p0/m, p0/m, z1.s, z3.s\n\t"
                 "addvl %[a], %[a], #2\n\t"
                 "addvl %[b], %[b], #2\n\t"
                 "subs w10, w10, #1\n\t"
                 "b.ne 20b\n\t"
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
                 "ld1w z0.s, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1w z2.s, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1w z3.s, p0/z, [%[b], #1, mul vl]\n\t"
                 "ld1w z4.s, p0/z, [%[a], #2, mul vl]\n\t"
                 "ld1w z6.s, p0/z, [%[b], #2, mul vl]\n\t"
                 "ld1w z7.s, p0/z, [%[b], #3, mul vl]\n\t"
                 "fmopa za0.s, p0/m, p0/m, z0.s, z2.s\n\t"
                 "fmopa za1.s, p0/m, p0/m, z0.s, z3.s\n\t"
                 "fmopa za2.s, p0/m, p0/m, z4.s, z6.s\n\t"
                 "fmopa za3.s, p0/m, p0/m, z4.s, z7.s\n\t"
                 "addvl %[a], %[a], #4\n\t"
                 "addvl %[b], %[b], #4\n\t"
                 "subs w15, w15, #1\n\t"
                 "b.ne 51b\n\t"
                 "52:\n\t"
                 "tbz w10, #0, 53f\n\t"
                 "ld1w z0.s, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1w z2.s, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1w z3.s, p0/z, [%[b], #1, mul vl]\n\t"
                 "fmopa za0.s, p0/m, p0/m, z0.s, z2.s\n\t"
                 "fmopa za1.s, p0/m, p0/m, z0.s, z3.s\n\t"
                 "addvl %[a], %[a], #2\n\t"
                 "addvl %[b], %[b], #2\n\t"
                 "53:\n\t"                               /* za0 += za2, za1 += za3 */
                 "mov w12, #0\n\t"
                 "60:\n\t"
                 "mova z0.s, p0/m, za0v.s[w12, 0]\n\t"
                 "mova z1.s, p0/m, za2v.s[w12, 0]\n\t"
                 "fadd z0.s, p0/m, z0.s, z1.s\n\t"
                 "mova za0v.s[w12, 0], p0/m, z0.s\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 60b\n\t"
                 "cbz x8, 3f\n\t"
                 "mov w12, #0\n\t"
                 "61:\n\t"
                 "mova z0.s, p0/m, za1v.s[w12, 0]\n\t"
                 "mova z1.s, p0/m, za3v.s[w12, 0]\n\t"
                 "fadd z0.s, p0/m, z0.s, z1.s\n\t"
                 "mova za1v.s[w12, 0], p0/m, z0.s\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w8\n\t"
                 "b.ne 61b\n\t"
                 "b 3f\n\t"
                 "54:\n\t"
                 "lsr w15, w10, #1\n\t"                  /* columns fit: za0/za2 take even k, za1/za3 odd k */
                 "cbz w15, 56f\n\t"
                 "55:\n\t"
                 "ld1w z0.s, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1w z1.s, p0/z, [%[a], #1, mul vl]\n\t"
                 "ld1w z2.s, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1w z4.s, p0/z, [%[a], #2, mul vl]\n\t"
                 "ld1w z5.s, p0/z, [%[a], #3, mul vl]\n\t"
                 "ld1w z6.s, p0/z, [%[b], #2, mul vl]\n\t"
                 "fmopa za0.s, p0/m, p0/m, z0.s, z2.s\n\t"
                 "fmopa za2.s, p0/m, p0/m, z1.s, z2.s\n\t"
                 "fmopa za1.s, p0/m, p0/m, z4.s, z6.s\n\t"
                 "fmopa za3.s, p0/m, p0/m, z5.s, z6.s\n\t"
                 "addvl %[a], %[a], #4\n\t"
                 "addvl %[b], %[b], #4\n\t"
                 "subs w15, w15, #1\n\t"
                 "b.ne 55b\n\t"
                 "56:\n\t"
                 "tbz w10, #0, 59f\n\t"
                 "ld1w z0.s, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1w z1.s, p0/z, [%[a], #1, mul vl]\n\t"
                 "ld1w z2.s, p0/z, [%[b], #0, mul vl]\n\t"
                 "fmopa za0.s, p0/m, p0/m, z0.s, z2.s\n\t"
                 "fmopa za2.s, p0/m, p0/m, z1.s, z2.s\n\t"
                 "addvl %[a], %[a], #2\n\t"
                 "addvl %[b], %[b], #2\n\t"
                 "59:\n\t"                               /* za0 += za1, za2 += za3 */
                 "mov w12, #0\n\t"
                 "62:\n\t"
                 "mova z0.s, p0/m, za0v.s[w12, 0]\n\t"
                 "mova z1.s, p0/m, za1v.s[w12, 0]\n\t"
                 "fadd z0.s, p0/m, z0.s, z1.s\n\t"
                 "mova za0v.s[w12, 0], p0/m, z0.s\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 62b\n\t"
                 "mov w12, #0\n\t"
                 "63:\n\t"
                 "mova z0.s, p0/m, za2v.s[w12, 0]\n\t"
                 "mova z1.s, p0/m, za3v.s[w12, 0]\n\t"
                 "fadd z0.s, p0/m, z0.s, z1.s\n\t"
                 "mova za2v.s[w12, 0], p0/m, z0.s\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 63b\n\t"
                 "b 3f\n\t"
                 "57:\n\t"
                 "lsr w15, w10, #2\n\t"                  /* both fit: za0 .. za3 take k modulo 4 */
                 "cbz w15, 65f\n\t"
                 "58:\n\t"
                 "ld1w z0.s, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1w z2.s, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1w z4.s, p0/z, [%[a], #2, mul vl]\n\t"
                 "ld1w z6.s, p0/z, [%[b], #2, mul vl]\n\t"
                 "ld1w z8.s, p0/z, [%[a], #4, mul vl]\n\t"
                 "ld1w z10.s, p0/z, [%[b], #4, mul vl]\n\t"
                 "ld1w z12.s, p0/z, [%[a], #6, mul vl]\n\t"
                 "ld1w z14.s, p0/z, [%[b], #6, mul vl]\n\t"
                 "fmopa za0.s, p0/m, p0/m, z0.s, z2.s\n\t"
                 "fmopa za1.s, p0/m, p0/m, z4.s, z6.s\n\t"
                 "fmopa za2.s, p0/m, p0/m, z8.s, z10.s\n\t"
                 "fmopa za3.s, p0/m, p0/m, z12.s, z14.s\n\t"
                 "addvl %[a], %[a], #8\n\t"
                 "addvl %[b], %[b], #8\n\t"
                 "subs w15, w15, #1\n\t"
                 "b.ne 58b\n\t"
                 "65:\n\t"
                 "ands w10, w10, #3\n\t"
                 "b.eq 67f\n\t"
                 "66:\n\t"
                 "ld1w z0.s, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1w z2.s, p0/z, [%[b], #0, mul vl]\n\t"
                 "fmopa za0.s, p0/m, p0/m, z0.s, z2.s\n\t"
                 "addvl %[a], %[a], #2\n\t"
                 "addvl %[b], %[b], #2\n\t"
                 "subs w10, w10, #1\n\t"
                 "b.ne 66b\n\t"
                 "67:\n\t"                               /* za0 += za1 + za2 + za3 */
                 "mov w12, #0\n\t"
                 "68:\n\t"
                 "mova z0.s, p0/m, za0v.s[w12, 0]\n\t"
                 "mova z1.s, p0/m, za1v.s[w12, 0]\n\t"
                 "mova z2.s, p0/m, za2v.s[w12, 0]\n\t"
                 "mova z3.s, p0/m, za3v.s[w12, 0]\n\t"
                 "fadd z0.s, p0/m, z0.s, z1.s\n\t"
                 "fadd z0.s, p0/m, z0.s, z2.s\n\t"
                 "fadd z0.s, p0/m, z0.s, z3.s\n\t"
                 "mova za0v.s[w12, 0], p0/m, z0.s\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 68b\n\t"

                 "3:\n\t"
                 "mov w12, #0\n\t"
                 "mov x13, %[c]\n\t"
                 "200:\n\t"
                 "st1w {za0v.s[w12, 0]}, p1, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "st1w {za2v.s[w12, 0]}, p2, [x14]\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w11\n\t"
                 "b.ne 200b\n\t"
                 "cbz x8, 29f\n\t"
                 "mov w15, #0\n\t"
                 "201:\n\t"
                 "st1w {za1v.s[w15, 0]}, p1, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "st1w {za3v.s[w15, 0]}, p2, [x14]\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w15, w15, #1\n\t"
                 "cmp w15, w8\n\t"
                 "b.ne 201b\n\t"
                 "29:\n\t"
                 "smstop\n\t"
                 "msr fpsr, xzr\n\t"
    : [a] "+&r"(A_ptr), [b] "+&r"(B_ptr)
    : [k] "r"(current_K), [c] "r"(C_ptr), [ldc_bytes] "r"(ldc_bytes), [beta_mode] "r"(beta_mode), [beta_ptr] "r"(beta_ptr), [m] "r"(m), [n] "r"(n)
    : "x8", "x9", "x10", "x11", "x12", "x13", "x14", "x15", "memory", "cc",
                         "v0", "v1", "v2", "v3", "v4", "v5", "v6", "v7",
                         "v8", "v9", "v10", "v11", "v12", "v13", "v14", "v15",
                         "v16", "v17", "v18", "v19", "v20", "v21", "v22", "v23",
                         "v24", "v25", "v26", "v27", "v28", "v29", "v30", "v31",
                         "z0", "z1", "z2", "z3", "z4", "z5", "z6", "z7",
                         "z8", "z9", "z10", "z11", "z12", "z13", "z14", "z15",
                         "z16", "z17", "z18", "z19", "z20", "z21", "z22", "z23",
                         "z24", "z25", "z26", "z27", "z28", "z29", "z30", "z31",
                         "p0", "p1", "p2", "p3", "p4", "p5", "p6", "p7",
                         "p8", "p9", "p10", "p11", "p12", "p13", "p14", "p15" SME_ZA_CLOBBER);
}

/* Rows (and columns) of C per tile: two streaming vectors. */
static int sgemm_sme_tile_edge(void) {
    static int t;
    if (t == 0) {
        uint64_t svl;
        __asm__ volatile("rdsvl %0, #1" : "=r"(svl)); /* streaming vector length in bytes */
        t = (int)(svl / 2);
    }
    return t;
}

static void sgemm_sme_NN(blasint M, blasint N, blasint K, float alpha, const float *A, blasint lda, const float *B, blasint ldb, float beta, float *C, blasint ldc)
{
    const int T = sgemm_sme_tile_edge(); /* rows (and columns) of C per tile */
    if (alpha == 0.0f || K == 0) {
        if (beta != 1.0f) {
            for (blasint j = 0; j < N; ++j) {
                for (blasint i = 0; i < M; ++i) {
                    C[i + j * ldc] = (beta == 0.0f) ? 0.0f : C[i + j * ldc] * beta;
                }
            }
        }
        return;
    }

#pragma omp parallel for schedule(dynamic, 1)
    for (blasint j = 0; j < N; j += NC) {
        /* per thread (and OpenMP task): the panels are never shared between threads */
        void *pool;
        const size_t kc = stdmin(KC, K), nb = kc * (stdmin(NC, N) + 2 * T), na = kc * (stdmin(MC, M) + 2 * T);
        float *B_pack = (float *)sme_buf_get((nb + na) * sizeof(float), &pool), *A_pack = B_pack + nb;
        blasint current_N = stdmin(NC, N - j);
        blasint N_pad = (current_N + T - 1) & -T;
        for (blasint k = 0; k < K; k += KC) {
            blasint current_K = stdmin(KC, K - k);
            size_t panel_stride_B = T * (size_t)current_K;
            int beta_mode = (k == 0) ? ((beta == 0.0f) ? 0 : (beta != 1.0f ? 1 : 2)) : 2;

            blasint N_main = current_N & -T;
            for (blasint jj = 0; jj < N_main; jj += T) {
                float *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (blasint kk = 0; kk < current_K; ++kk) {
                    const float *__restrict B_in = &B[(j + jj) * (size_t)ldb + k + kk];
                    for (int bc = 0; bc < T; bc += 4) { /* T is a multiple of 4 */
                        B_out[kk * T + bc + 0] = B_in[(bc + 0) * ldb];
                        B_out[kk * T + bc + 1] = B_in[(bc + 1) * ldb];
                        B_out[kk * T + bc + 2] = B_in[(bc + 2) * ldb];
                        B_out[kk * T + bc + 3] = B_in[(bc + 3) * ldb];
                    }
                }
            }
            if (N_main < current_N) {
                float *__restrict B_out = &B_pack[(N_main / T) * panel_stride_B];
                for (int bc = 0; bc < T; ++bc) {
                    if (N_main + bc < current_N) {
                        const float *__restrict B_col = &B[(j + N_main + bc) * (size_t)ldb + k];
                        for (blasint kk = 0; kk < current_K; ++kk) {
                            B_out[kk * T + bc] = B_col[kk];
                        }
                    }
                    else {
                        for (blasint kk = 0; kk < current_K; ++kk) {
                            B_out[kk * T + bc] = 0.0f;
                        }
                    }
                }
            }

            for (blasint i = 0; i < M; i += MC) {
                blasint current_M = stdmin(MC, M - i);
                blasint M_pad = (current_M + T - 1) & -T;
                size_t panel_stride_A = T * (size_t)current_K;
                float32x4_t valpha = vdupq_n_f32(alpha);

                blasint M_main = current_M & -T;
                for (blasint ii = 0; ii < M_main; ii += T) {
                    float *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (blasint kk = 0; kk < current_K; ++kk) {
                        const float *__restrict A_col = &A[(k + kk) * (size_t)lda + i + ii];
                        float *__restrict A_out_ptr = &A_out[kk * T];
                        { /* T / 4 is even: four registers at a time, then a pair (a 128-bit SVL) */
                            int v = 0;
                            for (; v + 4 <= T / 4; v += 4) {
                                vst1q_f32(&A_out_ptr[v * 4], vmulq_f32(vld1q_f32(&A_col[v * 4]), valpha));
                                vst1q_f32(&A_out_ptr[(v + 1) * 4], vmulq_f32(vld1q_f32(&A_col[(v + 1) * 4]), valpha));
                                vst1q_f32(&A_out_ptr[(v + 2) * 4], vmulq_f32(vld1q_f32(&A_col[(v + 2) * 4]), valpha));
                                vst1q_f32(&A_out_ptr[(v + 3) * 4], vmulq_f32(vld1q_f32(&A_col[(v + 3) * 4]), valpha));
                            }
                            for (; v < T / 4; v += 2) {
                                vst1q_f32(&A_out_ptr[v * 4], vmulq_f32(vld1q_f32(&A_col[v * 4]), valpha));
                                vst1q_f32(&A_out_ptr[(v + 1) * 4], vmulq_f32(vld1q_f32(&A_col[(v + 1) * 4]), valpha));
                            }
                        }
                    }
                }
                if (M_main < current_M) {
                    float *__restrict A_out = &A_pack[(M_main / T) * panel_stride_A];
                    for (blasint kk = 0; kk < current_K; ++kk) {
                        const float *__restrict A_col = &A[(k + kk) * (size_t)lda + i + M_main];
                        for (blasint br = 0; br < current_M - M_main; ++br) {
                            A_out[kk * T + br] = A_col[br] * alpha;
                        }
                        for (int br = current_M - M_main; br < T; ++br) {
                            A_out[kk * T + br] = 0.0f;
                        }
                    }
                }

                for (blasint jj = 0; jj < N_pad; jj += T) {
                    blasint current_N_block = stdmin(T, current_N - jj);
                    float *B_ptr = &B_pack[(jj / T) * panel_stride_B];
                    for (blasint ii = 0; ii < M_pad; ii += T) {
                        int current_M_block = stdmin(T, current_M - ii);
                        float *A_ptr = &A_pack[(ii / T) * panel_stride_A];
                        float *C_ptr = &C[(i + ii) + (j + jj) * ldc];

                        if (current_M_block == T && current_N_block == T) {
                            sgemm_sme_compute_tile(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta);
                        }
                        else {
                            sgemm_sme_compute_tile_mn(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta, current_M_block, current_N_block);
                        }
                    }
                }
            }
        }
        sme_buf_put(pool);
    }
}

static void sgemm_sme_TN(int M, int N, int K, float alpha, const float *A, int lda, const float *B, int ldb, float beta, float *C, int ldc)
{
    const int T = sgemm_sme_tile_edge(); /* rows (and columns) of C per tile */
    if (alpha == 0.0f || K == 0) {
        if (beta != 1.0f) {
            for (int j = 0; j < N; ++j) {
                for (int i = 0; i < M; ++i) {
                    C[i + j * ldc] = (beta == 0.0f) ? 0.0f : C[i + j * ldc] * beta;
                }
            }
        }
        return;
    }

#pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < N; j += NC) {
        /* per thread (and OpenMP task): the panels are never shared between threads */
        void *pool;
        const size_t kc = stdmin(KC, K), nb = kc * (stdmin(NC, N) + 2 * T), na = kc * (stdmin(MC, M) + 2 * T);
        float *B_pack = (float *)sme_buf_get((nb + na) * sizeof(float), &pool), *A_pack = B_pack + nb;
        int current_N = stdmin(NC, N - j);
        int N_pad = (current_N + T - 1) & -T;
        for (int k = 0; k < K; k += KC) {
            int current_K = stdmin(KC, K - k);
            size_t panel_stride_B = T * (size_t)current_K;
            int beta_mode = (k == 0) ? ((beta == 0.0f) ? 0 : (beta != 1.0f ? 1 : 2)) : 2;

            int N_main = current_N & -T;
            for (int jj = 0; jj < N_main; jj += T) {
                float *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    const float *__restrict B_in = &B[(j + jj) * (size_t)ldb + k + kk];
                    for (int bc = 0; bc < T; bc += 4) { /* T is a multiple of 4 */
                        B_out[kk * T + bc + 0] = B_in[(bc + 0) * ldb];
                        B_out[kk * T + bc + 1] = B_in[(bc + 1) * ldb];
                        B_out[kk * T + bc + 2] = B_in[(bc + 2) * ldb];
                        B_out[kk * T + bc + 3] = B_in[(bc + 3) * ldb];
                    }
                }
            }
            if (N_main < current_N) {
                float *__restrict B_out = &B_pack[(N_main / T) * panel_stride_B];
                for (int bc = 0; bc < T; ++bc) {
                    if (N_main + bc < current_N) {
                        const float *__restrict B_col = &B[(j + N_main + bc) * (size_t)ldb + k];
                        for (int kk = 0; kk < current_K; ++kk) {
                            B_out[kk * T + bc] = B_col[kk];
                        }
                    }
                    else {
                        for (int kk = 0; kk < current_K; ++kk) {
                            B_out[kk * T + bc] = 0.0f;
                        }
                    }
                }
            }

            for (int i = 0; i < M; i += MC) {
                int current_M = stdmin(MC, M - i);
                int M_pad = (current_M + T - 1) & -T;
                size_t panel_stride_A = T * (size_t)current_K;

                int M_main = current_M & -T;
                for (int ii = 0; ii < M_main; ii += T) {
                    float *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        const float *__restrict A_in = &A[(i + ii) * (size_t)lda + k + kk];
                        for (int br = 0; br < T; br += 4) { /* T is a multiple of 4 */
                            A_out[kk * T + br + 0] = A_in[(br + 0) * lda] * alpha;
                            A_out[kk * T + br + 1] = A_in[(br + 1) * lda] * alpha;
                            A_out[kk * T + br + 2] = A_in[(br + 2) * lda] * alpha;
                            A_out[kk * T + br + 3] = A_in[(br + 3) * lda] * alpha;
                        }
                    }
                }
                if (M_main < current_M) {
                    float *__restrict A_out = &A_pack[(M_main / T) * panel_stride_A];
                    for (int br = 0; br < T; ++br) {
                        if (M_main + br < current_M) {
                            const float *__restrict A_row = &A[(i + M_main + br) * (size_t)lda + k];
                            for (int kk = 0; kk < current_K; ++kk) {
                                A_out[kk * T + br] = A_row[kk] * alpha;
                            }
                        }
                        else {
                            for (int kk = 0; kk < current_K; ++kk) {
                                A_out[kk * T + br] = 0.0f;
                            }
                        }
                    }
                }

                for (int jj = 0; jj < N_pad; jj += T) {
                    int current_N_block = stdmin(T, current_N - jj);
                    float *B_ptr = &B_pack[(jj / T) * panel_stride_B];
                    for (int ii = 0; ii < M_pad; ii += T) {
                        int current_M_block = stdmin(T, current_M - ii);
                        float *A_ptr = &A_pack[(ii / T) * panel_stride_A];
                        float *C_ptr = &C[(i + ii) + (j + jj) * ldc];

                        if (current_M_block == T && current_N_block == T) {
                            sgemm_sme_compute_tile(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta);
                        }
                        else {
                            sgemm_sme_compute_tile_mn(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta, current_M_block, current_N_block);
                        }
                    }
                }
            }
        }
        sme_buf_put(pool);
    }
}

static void sgemm_sme_NT(int M, int N, int K, float alpha, const float *A, int lda, const float *B, int ldb, float beta, float *C, int ldc)
{
    const int T = sgemm_sme_tile_edge(); /* rows (and columns) of C per tile */
    if (alpha == 0.0f || K == 0) {
        if (beta != 1.0f) {
            for (int j = 0; j < N; ++j) {
                for (int i = 0; i < M; ++i) {
                    C[i + j * ldc] = (beta == 0.0f) ? 0.0f : C[i + j * ldc] * beta;
                }
            }
        }
        return;
    }

#pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < N; j += NC) {
        /* per thread (and OpenMP task): the panels are never shared between threads */
        void *pool;
        const size_t kc = stdmin(KC, K), nb = kc * (stdmin(NC, N) + 2 * T), na = kc * (stdmin(MC, M) + 2 * T);
        float *B_pack = (float *)sme_buf_get((nb + na) * sizeof(float), &pool), *A_pack = B_pack + nb;
        int current_N = stdmin(NC, N - j);
        int N_pad = (current_N + T - 1) & -T;
        for (int k = 0; k < K; k += KC) {
            int current_K = stdmin(KC, K - k);
            size_t panel_stride_B = T * (size_t)current_K;
            int beta_mode = (k == 0) ? ((beta == 0.0f) ? 0 : (beta != 1.0f ? 1 : 2)) : 2;

            int N_main = current_N & -T;
            for (int jj = 0; jj < N_main; jj += T) {
                float *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    const float *__restrict B_col = &B[(k + kk) * (size_t)ldb + j + jj];
                    float *__restrict B_out_ptr = &B_out[kk * T];
                    { /* T / 4 is even: four registers at a time, then a pair (a 128-bit SVL) */
                        int v = 0;
                        for (; v + 4 <= T / 4; v += 4) {
                            vst1q_f32(&B_out_ptr[v * 4], vld1q_f32(&B_col[v * 4]));
                            vst1q_f32(&B_out_ptr[(v + 1) * 4], vld1q_f32(&B_col[(v + 1) * 4]));
                            vst1q_f32(&B_out_ptr[(v + 2) * 4], vld1q_f32(&B_col[(v + 2) * 4]));
                            vst1q_f32(&B_out_ptr[(v + 3) * 4], vld1q_f32(&B_col[(v + 3) * 4]));
                        }
                        for (; v < T / 4; v += 2) {
                            vst1q_f32(&B_out_ptr[v * 4], vld1q_f32(&B_col[v * 4]));
                            vst1q_f32(&B_out_ptr[(v + 1) * 4], vld1q_f32(&B_col[(v + 1) * 4]));
                        }
                    }
                }
            }
            if (N_main < current_N) {
                float *__restrict B_out = &B_pack[(N_main / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    const float *__restrict B_row = &B[(k + kk) * (size_t)ldb + j + N_main];
                    for (int bc = 0; bc < current_N - N_main; ++bc) {
                        B_out[kk * T + bc] = B_row[bc];
                    }
                    for (int bc = current_N - N_main; bc < T; ++bc) {
                        B_out[kk * T + bc] = 0.0f;
                    }
                }
            }

            for (int i = 0; i < M; i += MC) {
                int current_M = stdmin(MC, M - i);
                int M_pad = (current_M + T - 1) & -T;
                size_t panel_stride_A = T * (size_t)current_K;
                float32x4_t valpha = vdupq_n_f32(alpha);

                int M_main = current_M & -T;
                for (int ii = 0; ii < M_main; ii += T) {
                    float *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        const float *__restrict A_col = &A[(k + kk) * (size_t)lda + i + ii];
                        float *__restrict A_out_ptr = &A_out[kk * T];
                        { /* T / 4 is even: four registers at a time, then a pair (a 128-bit SVL) */
                            int v = 0;
                            for (; v + 4 <= T / 4; v += 4) {
                                vst1q_f32(&A_out_ptr[v * 4], vmulq_f32(vld1q_f32(&A_col[v * 4]), valpha));
                                vst1q_f32(&A_out_ptr[(v + 1) * 4], vmulq_f32(vld1q_f32(&A_col[(v + 1) * 4]), valpha));
                                vst1q_f32(&A_out_ptr[(v + 2) * 4], vmulq_f32(vld1q_f32(&A_col[(v + 2) * 4]), valpha));
                                vst1q_f32(&A_out_ptr[(v + 3) * 4], vmulq_f32(vld1q_f32(&A_col[(v + 3) * 4]), valpha));
                            }
                            for (; v < T / 4; v += 2) {
                                vst1q_f32(&A_out_ptr[v * 4], vmulq_f32(vld1q_f32(&A_col[v * 4]), valpha));
                                vst1q_f32(&A_out_ptr[(v + 1) * 4], vmulq_f32(vld1q_f32(&A_col[(v + 1) * 4]), valpha));
                            }
                        }
                    }
                }
                if (M_main < current_M) {
                    float *__restrict A_out = &A_pack[(M_main / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        const float *__restrict A_col = &A[(k + kk) * (size_t)lda + i + M_main];
                        for (int br = 0; br < current_M - M_main; ++br) {
                            A_out[kk * T + br] = A_col[br] * alpha;
                        }
                        for (int br = current_M - M_main; br < T; ++br) {
                            A_out[kk * T + br] = 0.0f;
                        }
                    }
                }

                for (int jj = 0; jj < N_pad; jj += T) {
                    int current_N_block = stdmin(T, current_N - jj);
                    float *B_ptr = &B_pack[(jj / T) * panel_stride_B];
                    for (int ii = 0; ii < M_pad; ii += T) {
                        int current_M_block = stdmin(T, current_M - ii);
                        float *A_ptr = &A_pack[(ii / T) * panel_stride_A];
                        float *C_ptr = &C[(i + ii) + (j + jj) * ldc];

                        if (current_M_block == T && current_N_block == T) {
                            sgemm_sme_compute_tile(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta);
                        }
                        else {
                            sgemm_sme_compute_tile_mn(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta, current_M_block, current_N_block);
                        }
                    }
                }
            }
        }
        sme_buf_put(pool);
    }
}

static void sgemm_sme_TT(int M, int N, int K, float alpha, const float *A, int lda, const float *B, int ldb, float beta, float *C, int ldc)
{
    const int T = sgemm_sme_tile_edge(); /* rows (and columns) of C per tile */
    if (alpha == 0.0f || K == 0) {
        if (beta != 1.0f) {
            for (int j = 0; j < N; ++j) {
                for (int i = 0; i < M; ++i) {
                    C[i + j * ldc] = (beta == 0.0f) ? 0.0f : C[i + j * ldc] * beta;
                }
            }
        }
        return;
    }

#pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < N; j += NC) {
        /* per thread (and OpenMP task): the panels are never shared between threads */
        void *pool;
        const size_t kc = stdmin(KC, K), nb = kc * (stdmin(NC, N) + 2 * T), na = kc * (stdmin(MC, M) + 2 * T);
        float *B_pack = (float *)sme_buf_get((nb + na) * sizeof(float), &pool), *A_pack = B_pack + nb;
        int current_N = stdmin(NC, N - j);
        int N_pad = (current_N + T - 1) & -T;
        for (int k = 0; k < K; k += KC) {
            int current_K = stdmin(KC, K - k);
            size_t panel_stride_B = T * (size_t)current_K;
            int beta_mode = (k == 0) ? ((beta == 0.0f) ? 0 : (beta != 1.0f ? 1 : 2)) : 2;

            int N_main = current_N & -T;
            for (int jj = 0; jj < N_main; jj += T) {
                float *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    const float *__restrict B_col = &B[(k + kk) * (size_t)ldb + j + jj];
                    float *__restrict B_out_ptr = &B_out[kk * T];
                    { /* T / 4 is even: four registers at a time, then a pair (a 128-bit SVL) */
                        int v = 0;
                        for (; v + 4 <= T / 4; v += 4) {
                            vst1q_f32(&B_out_ptr[v * 4], vld1q_f32(&B_col[v * 4]));
                            vst1q_f32(&B_out_ptr[(v + 1) * 4], vld1q_f32(&B_col[(v + 1) * 4]));
                            vst1q_f32(&B_out_ptr[(v + 2) * 4], vld1q_f32(&B_col[(v + 2) * 4]));
                            vst1q_f32(&B_out_ptr[(v + 3) * 4], vld1q_f32(&B_col[(v + 3) * 4]));
                        }
                        for (; v < T / 4; v += 2) {
                            vst1q_f32(&B_out_ptr[v * 4], vld1q_f32(&B_col[v * 4]));
                            vst1q_f32(&B_out_ptr[(v + 1) * 4], vld1q_f32(&B_col[(v + 1) * 4]));
                        }
                    }
                }
            }
            if (N_main < current_N) {
                float *__restrict B_out = &B_pack[(N_main / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    const float *__restrict B_row = &B[(k + kk) * (size_t)ldb + j + N_main];
                    for (int bc = 0; bc < current_N - N_main; ++bc) {
                        B_out[kk * T + bc] = B_row[bc];
                    }
                    for (int bc = current_N - N_main; bc < T; ++bc) {
                        B_out[kk * T + bc] = 0.0f;
                    }
                }
            }

            for (int i = 0; i < M; i += MC) {
                int current_M = stdmin(MC, M - i);
                int M_pad = (current_M + T - 1) & -T;
                size_t panel_stride_A = T * (size_t)current_K;

                int M_main = current_M & -T;
                for (int ii = 0; ii < M_main; ii += T) {
                    float *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        const float *__restrict A_in = &A[(i + ii) * (size_t)lda + k + kk];
                        for (int br = 0; br < T; br += 4) { /* T is a multiple of 4 */
                            A_out[kk * T + br + 0] = A_in[(br + 0) * lda] * alpha;
                            A_out[kk * T + br + 1] = A_in[(br + 1) * lda] * alpha;
                            A_out[kk * T + br + 2] = A_in[(br + 2) * lda] * alpha;
                            A_out[kk * T + br + 3] = A_in[(br + 3) * lda] * alpha;
                        }
                    }
                }
                if (M_main < current_M) {
                    float *__restrict A_out = &A_pack[(M_main / T) * panel_stride_A];
                    for (int br = 0; br < T; ++br) {
                        if (M_main + br < current_M) {
                            const float *__restrict A_row = &A[(i + M_main + br) * (size_t)lda + k];
                            for (int kk = 0; kk < current_K; ++kk) {
                                A_out[kk * T + br] = A_row[kk] * alpha;
                            }
                        }
                        else {
                            for (int kk = 0; kk < current_K; ++kk) {
                                A_out[kk * T + br] = 0.0f;
                            }
                        }
                    }
                }

                for (int jj = 0; jj < N_pad; jj += T) {
                    int current_N_block = stdmin(T, current_N - jj);
                    float *B_ptr = &B_pack[(jj / T) * panel_stride_B];
                    for (int ii = 0; ii < M_pad; ii += T) {
                        int current_M_block = stdmin(T, current_M - ii);
                        float *A_ptr = &A_pack[(ii / T) * panel_stride_A];
                        float *C_ptr = &C[(i + ii) + (j + jj) * ldc];

                        if (current_M_block == T && current_N_block == T) {
                            sgemm_sme_compute_tile(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta);
                        }
                        else {
                            sgemm_sme_compute_tile_mn(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta, current_M_block, current_N_block);
                        }
                    }
                }
            }
        }
        sme_buf_put(pool);
    }
}


void CNAME(char *transa,  char *transb, BLASLONG m,  BLASLONG n,  BLASLONG k,  float *alpha,  float *a,  BLASLONG lda,  float *b,  BLASLONG ldb,  float *beta, float *c,  BLASLONG ldc)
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
        sgemm_sme_NN(m, n, k, *alpha, a, lda, b, ldb, *beta, c, ldc);
    }
    else if (trans_a && !trans_b) {
        sgemm_sme_TN(m, n, k, *alpha, a, lda, b, ldb, *beta, c, ldc);
    }
    else if (!trans_a && trans_b) {
        sgemm_sme_NT(m, n, k, *alpha, a, lda, b, ldb, *beta, c, ldc);
    }
    else {
        sgemm_sme_TT(m, n, k, *alpha, a, lda, b, ldb, *beta, c, ldc);
    }
}
