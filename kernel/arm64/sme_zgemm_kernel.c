#include <arm_neon.h>
#include <stddef.h>
#include <stdalign.h>
#include <stdbool.h>
#include "common.h"
#include "sme_gemm_buffer.h"
#include "sme_fpsr.h"
#ifndef stdmin
#define stdmin(a,b)   (a>b? b:a)
#endif

typedef double _Complex zdouble;
/* "zdouble z = {r, i}" is a clang extension (GCC takes r only), and CMPLX needs C11 and a C library that defines it for the compiler */
static inline zdouble zdouble_make(double r, double i) {
zdouble z;
__real__ z = r;
__imag__ z = i;
return z;
}

static zdouble CDMUL(zdouble a, zdouble b,bool conja, bool conjb) {
double ra=creal(a);
double rb=creal(b);
double ia=conja ? -cimag(a) : cimag(a);
double ib=conjb ? -cimag(b) : cimag(b);
double r1=ra*rb;
double r2=ia*ib;
double r=r1-r2;
double i=(ra+ia)*(rb+ib)-r1-r2;
zdouble res=zdouble_make(r,i);
return res;
}


static zdouble cdzero=0.;
static zdouble cdone=1.;


#define MC 128
#define KC 1024
#define NC 512

static inline void zgemm_sme_compute_tile(int current_K, const double *A_ptr, const double *B_ptr, zdouble *C_ptr, size_t ldc, int beta_mode, const zdouble *beta_ptr)
{
    size_t ldc_bytes = ldc * sizeof(zdouble);

    asm volatile("smstart\n\t"
                 "cntd x9\n\t" /* complex elements per tile edge */
		 "ptrue p0.d\n\t"
                 "zero {za}\n\t"
                 "cmp %w[beta_mode], #0\n\t"
                 "b.eq 19f\n\t"

                 // FIX: Load Beta Real and Imaginary components and replicate them
                 "cmp %w[beta_mode], #1\n\t"
                 "b.ne 10f\n\t"
                 "ld1rd z30.d, p0/z, [%[beta_ptr]]\n\t" // Load beta.real()
                 "add x15, %[beta_ptr], #8\n\t"
                 "ld1rd z31.d, p0/z, [x15]\n\t" // Load beta.imag()
                 "10:\n\t"

                 "mov w12, #0\n\t"
                 "mov x13, %[c]\n\t"
                 "100:\n\t"
                 "ld1d z0.d, p0/z, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "ld1d z1.d, p0/z, [x14]\n\t"
                 "uzp1 z2.d, z0.d, z1.d\n\t" // z2 = C_re
                 "uzp2 z3.d, z0.d, z1.d\n\t" // z3 = C_im

                 "cmp %w[beta_mode], #1\n\t"
                 "b.ne 101f\n\t"

                 // FIX: Fully implemented Complex Beta Multiplication using movprfx
                 "movprfx z4, z2\n\t"
                 "fmul z4.d, p0/m, z4.d, z30.d\n\t" // z4 = Cre * Bre
                 "movprfx z5, z3\n\t"
                 "fmul z5.d, p0/m, z5.d, z31.d\n\t" // z5 = Cim * Bim
                 "movprfx z6, z4\n\t"
                 "fsub z6.d, p0/m, z6.d, z5.d\n\t" // z6 = Cre' (Cre*Bre - Cim*Bim)

                 "movprfx z8, z2\n\t"
                 "fmul z8.d, p0/m, z8.d, z31.d\n\t" // z8 = Cre * Bim
                 "movprfx z9, z3\n\t"
                 "fmul z9.d, p0/m, z9.d, z30.d\n\t" // z9 = Cim * Bre
                 "movprfx z7, z8\n\t"
                 "fadd z7.d, p0/m, z7.d, z9.d\n\t" // z7 = Cim' (Cre*Bim + Cim*Bre)

                 "mova za0v.d[w12, 0], p0/m, z6.d\n\t"
                 "mova za2v.d[w12, 0], p0/m, z7.d\n\t"
                 "b 102f\n\t"

                 "101:\n\t" // Fallback: beta == 1.0
                 "mova za0v.d[w12, 0], p0/m, z2.d\n\t"
                 "mova za2v.d[w12, 0], p0/m, z3.d\n\t"

                 "102:\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w9\n\t"
                 "b.ne 100b\n\t"

                 "19:\n\t"
                 "mov w10, %w[k]\n\t"
                 "cbz w10, 3f\n\t"
                 "11:\n\t"
                 "ld1d z0.d, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1d z1.d, p0/z, [%[a], #1, mul vl]\n\t"
                 "ld1d z2.d, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1d z3.d, p0/z, [%[b], #1, mul vl]\n\t"
                 "fmopa za0.d, p0/m, p0/m, z0.d, z2.d\n\t"
                 "fmopa za1.d, p0/m, p0/m, z1.d, z3.d\n\t"
                 "fmopa za2.d, p0/m, p0/m, z0.d, z3.d\n\t"
                 "fmopa za3.d, p0/m, p0/m, z1.d, z2.d\n\t"
                 "addvl %[a], %[a], #2\n\t"
                 "addvl %[b], %[b], #2\n\t"
                 "subs w10, w10, #1\n\t"
                 "b.ne 11b\n\t"

                 "3:\n\t"
                 "mov w12, #0\n\t"
                 "mov x13, %[c]\n\t"
                 "200:\n\t"
                 "mova z0.d, p0/m, za0v.d[w12, 0]\n\t"
                 "mova z1.d, p0/m, za1v.d[w12, 0]\n\t"
                 "mova z2.d, p0/m, za2v.d[w12, 0]\n\t"
                 "mova z3.d, p0/m, za3v.d[w12, 0]\n\t"

                 // FIX: Non-destructive SVE arithmetic
                 "movprfx z4, z0\n\t"
                 "fsub z4.d, p0/m, z4.d, z1.d\n\t"
                 "movprfx z5, z2\n\t"
                 "fadd z5.d, p0/m, z5.d, z3.d\n\t"

                 "zip1 z6.d, z4.d, z5.d\n\t"
                 "zip2 z7.d, z4.d, z5.d\n\t"
                 "st1d z6.d, p0, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "st1d z7.d, p0, [x14]\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, w9\n\t"
                 "b.ne 200b\n\t"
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
      "p0", "p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8",
      "p9", "p10", "p11", "p12", "p13", "p14", "p15" SME_ZA_CLOBBER);

}

/* A tile of m (<= T) rows and n (<= T) columns of C, read and written in place:
   predicated rows (whilelt), columns bounded by the slice loops. */
static inline void zgemm_sme_compute_tile_mn(int current_K, const double *A_ptr, const double *B_ptr, zdouble *C_ptr, size_t ldc, int beta_mode, const zdouble *beta_ptr, int64_t m, int64_t n)
{
    size_t ldc_bytes = ldc * sizeof(zdouble);

    asm volatile("smstart\n\t"
                 "cntd x9\n\t" /* complex elements per tile edge */
                 "lsl x11, %[m], #1\n\t"           /* reals (re, im) in a column of the tile */
                 "whilelt p1.d, xzr, x11\n\t"     /* the first vector of a column */
                 "whilelt p2.d, x9, x11\n\t"      /* the second one */
		 "ptrue p0.d\n\t"
                 "zero {za}\n\t"
                 "cmp %w[beta_mode], #0\n\t"
                 "b.eq 19f\n\t"

                 // FIX: Load Beta Real and Imaginary components and replicate them
                 "cmp %w[beta_mode], #1\n\t"
                 "b.ne 10f\n\t"
                 "ld1rd z30.d, p0/z, [%[beta_ptr]]\n\t" // Load beta.real()
                 "add x15, %[beta_ptr], #8\n\t"
                 "ld1rd z31.d, p0/z, [x15]\n\t" // Load beta.imag()
                 "10:\n\t"

                 "mov w12, #0\n\t"
                 "mov x13, %[c]\n\t"
                 "100:\n\t"
                 "ld1d z0.d, p1/z, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "ld1d z1.d, p2/z, [x14]\n\t"
                 "uzp1 z2.d, z0.d, z1.d\n\t" // z2 = C_re
                 "uzp2 z3.d, z0.d, z1.d\n\t" // z3 = C_im

                 "cmp %w[beta_mode], #1\n\t"
                 "b.ne 101f\n\t"

                 // FIX: Fully implemented Complex Beta Multiplication using movprfx
                 "movprfx z4, z2\n\t"
                 "fmul z4.d, p0/m, z4.d, z30.d\n\t" // z4 = Cre * Bre
                 "movprfx z5, z3\n\t"
                 "fmul z5.d, p0/m, z5.d, z31.d\n\t" // z5 = Cim * Bim
                 "movprfx z6, z4\n\t"
                 "fsub z6.d, p0/m, z6.d, z5.d\n\t" // z6 = Cre' (Cre*Bre - Cim*Bim)

                 "movprfx z8, z2\n\t"
                 "fmul z8.d, p0/m, z8.d, z31.d\n\t" // z8 = Cre * Bim
                 "movprfx z9, z3\n\t"
                 "fmul z9.d, p0/m, z9.d, z30.d\n\t" // z9 = Cim * Bre
                 "movprfx z7, z8\n\t"
                 "fadd z7.d, p0/m, z7.d, z9.d\n\t" // z7 = Cim' (Cre*Bim + Cim*Bre)

                 "mova za0v.d[w12, 0], p0/m, z6.d\n\t"
                 "mova za2v.d[w12, 0], p0/m, z7.d\n\t"
                 "b 102f\n\t"

                 "101:\n\t" // Fallback: beta == 1.0
                 "mova za0v.d[w12, 0], p0/m, z2.d\n\t"
                 "mova za2v.d[w12, 0], p0/m, z3.d\n\t"

                 "102:\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, %w[n]\n\t"
                 "b.ne 100b\n\t"

                 "19:\n\t"
                 "mov w10, %w[k]\n\t"
                 "cbz w10, 3f\n\t"
                 "11:\n\t"
                 "ld1d z0.d, p0/z, [%[a], #0, mul vl]\n\t"
                 "ld1d z1.d, p0/z, [%[a], #1, mul vl]\n\t"
                 "ld1d z2.d, p0/z, [%[b], #0, mul vl]\n\t"
                 "ld1d z3.d, p0/z, [%[b], #1, mul vl]\n\t"
                 "fmopa za0.d, p0/m, p0/m, z0.d, z2.d\n\t"
                 "fmopa za1.d, p0/m, p0/m, z1.d, z3.d\n\t"
                 "fmopa za2.d, p0/m, p0/m, z0.d, z3.d\n\t"
                 "fmopa za3.d, p0/m, p0/m, z1.d, z2.d\n\t"
                 "addvl %[a], %[a], #2\n\t"
                 "addvl %[b], %[b], #2\n\t"
                 "subs w10, w10, #1\n\t"
                 "b.ne 11b\n\t"

                 "3:\n\t"
                 "mov w12, #0\n\t"
                 "mov x13, %[c]\n\t"
                 "200:\n\t"
                 "mova z0.d, p0/m, za0v.d[w12, 0]\n\t"
                 "mova z1.d, p0/m, za1v.d[w12, 0]\n\t"
                 "mova z2.d, p0/m, za2v.d[w12, 0]\n\t"
                 "mova z3.d, p0/m, za3v.d[w12, 0]\n\t"

                 // FIX: Non-destructive SVE arithmetic
                 "movprfx z4, z0\n\t"
                 "fsub z4.d, p0/m, z4.d, z1.d\n\t"
                 "movprfx z5, z2\n\t"
                 "fadd z5.d, p0/m, z5.d, z3.d\n\t"

                 "zip1 z6.d, z4.d, z5.d\n\t"
                 "zip2 z7.d, z4.d, z5.d\n\t"
                 "st1d z6.d, p1, [x13]\n\t"
                 "addvl x14, x13, #1\n\t"
                 "st1d z7.d, p2, [x14]\n\t"
                 "add x13, x13, %[ldc_bytes]\n\t"
                 "add w12, w12, #1\n\t"
                 "cmp w12, %w[n]\n\t"
                 "b.ne 200b\n\t"
                 "smstop\n\t"
                 "msr fpsr, xzr\n\t"
    : [a] "+&r"(A_ptr), [b] "+&r"(B_ptr)
    : [k] "r"(current_K), [c] "r"(C_ptr), [ldc_bytes] "r"(ldc_bytes), [beta_mode] "r"(beta_mode), [beta_ptr] "r"(beta_ptr), [m] "r"(m), [n] "r"(n)
    : "x9", "x10", "x11", "x12", "x13", "x14", "x15", "memory", "cc",
      "v0", "v1", "v2", "v3", "v4", "v5", "v6", "v7",
      "v8", "v9", "v10", "v11", "v12", "v13", "v14", "v15",
      "v16", "v17", "v18", "v19", "v20", "v21", "v22", "v23",
      "v24", "v25", "v26", "v27", "v28", "v29", "v30", "v31",
      "z0", "z1", "z2", "z3", "z4", "z5", "z6", "z7",
      "z8", "z9", "z10", "z11", "z12", "z13", "z14", "z15",
      "z16", "z17", "z18", "z19", "z20", "z21", "z22", "z23",
      "z24", "z25", "z26", "z27", "z28", "z29", "z30", "z31",
      "p0", "p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8",
      "p9", "p10", "p11", "p12", "p13", "p14", "p15" SME_ZA_CLOBBER);

}

/* Complex elements per tile edge: one streaming vector of reals. */
static int zgemm_sme_tile_edge(void) {
    static int t;
    if (t == 0) {
        uint64_t svl;
        __asm__ volatile("rdsvl %0, #1" : "=r"(svl)); /* streaming vector length in bytes */
        t = (int)(svl / sizeof(double));
    }
    return t;
}

static void zgemm_sme_NN(int M, int N, int K, const zdouble alpha, const zdouble *A, int lda, const zdouble *b, int ldb, const zdouble beta, zdouble *C, int ldc, bool conja, bool conjb)
{
    const int T = zgemm_sme_tile_edge();

    if (alpha == cdzero || K == 0) {
        if (beta != cdone) {
            for (int j = 0; j < N; ++j) {
                for (int i = 0; i < M; ++i) {
                    C[i + j * ldc] = (beta == cdzero) ? 0.0f : C[i + j * ldc] * beta;
                }
            }
        }
        return;
    }

#pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < N; j += NC) {
        /* per thread (and OpenMP task): the panels are never shared between threads */
        void *pool;
        const size_t kc = stdmin(KC, K), nb = kc * (stdmin(NC, N) + 4 * T) * 2, na = kc * (stdmin(MC, M) + 4 * T) * 2;
        double *B_pack = (double *)sme_buf_get((nb + na) * sizeof(double), &pool), *A_pack = B_pack + nb;
        int current_N = stdmin(NC, N - j);
        int N_pad = (current_N + T - 1) & -T;
        for (int k = 0; k < K; k += KC) {
            int current_K = stdmin(KC, K - k);
            size_t panel_stride_B = 2 * T * (size_t)current_K;
            int beta_mode = (k == 0) ? ((beta == cdzero) ? 0 : (beta != cdone ? 1 : 2)) : 2;

            for (int jj = 0; jj < current_N; jj += T) {
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    for (int bc = 0; bc < T; ++bc) {
                        zdouble val = (jj + bc < current_N) ? b[(j + jj + bc) * ldb + k + kk] : cdzero;
                        B_out[kk * 2 * T + bc] = creal(val);
                        B_out[kk * 2 * T + T + bc] = conjb ? -cimag(val) : cimag(val);
                    }
                }
            }
            for (int i = 0; i < M; i += MC) {
                int current_M = stdmin(MC, M - i);
                int M_pad = (current_M + T - 1) & -T;
                size_t panel_stride_A = 2 * T * (size_t)current_K;
                for (int ii = 0; ii < current_M; ii += T) {
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        for (int br = 0; br < T; ++br) {
                            zdouble val = (ii + br < current_M) ? CDMUL(A[(k + kk) * lda + i + ii + br] ,alpha,conja,0) : cdzero;
                            A_out[kk * 2 * T + br] = creal(val);
                            A_out[kk * 2 * T + T + br] = cimag(val);
                        }
                    }
                }
                for (int jj = 0; jj < N_pad; jj += T) {
                    int current_N_block = stdmin(T, current_N - jj);
                    double *B_ptr = &B_pack[(jj / T) * panel_stride_B];
                    for (int ii = 0; ii < M_pad; ii += T) {
                        int current_M_block = stdmin(T, current_M - ii);
                        double *A_ptr = &A_pack[(ii / T) * panel_stride_A];
                        zdouble *C_ptr = &C[(i + ii) + (j + jj) * ldc];
                        if (current_M_block == T && current_N_block == T) {
                            zgemm_sme_compute_tile(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta);
                        }
                        else {
                            zgemm_sme_compute_tile_mn(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta, current_M_block, current_N_block);
                        }
                    }
                }
            }
        }
        sme_buf_put(pool);
    }
}

static void zgemm_sme_TN(int M, int N, int K, const zdouble alpha, const zdouble *A, int lda, const zdouble *b, int ldb, const zdouble beta, zdouble *C, int ldc, bool conja, bool conjb)
{
    const int T = zgemm_sme_tile_edge();
    if (alpha == cdzero || K == 0) {
        if (beta != cdone) {
            for (int j = 0; j < N; ++j) {
                for (int i = 0; i < M; ++i) {
                    C[i + j * ldc] = (beta == cdzero) ? 0.0f : C[i + j * ldc] * beta;
                }
            }
        }
        return;
    }

#pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < N; j += NC) {
        /* per thread (and OpenMP task): the panels are never shared between threads */
        void *pool;
        const size_t kc = stdmin(KC, K), nb = kc * (stdmin(NC, N) + 4 * T) * 2, na = kc * (stdmin(MC, M) + 4 * T) * 2;
        double *B_pack = (double *)sme_buf_get((nb + na) * sizeof(double), &pool), *A_pack = B_pack + nb;
        int current_N = stdmin(NC, N - j);
        int N_pad = (current_N + T - 1) & -T;
        for (int k = 0; k < K; k += KC) {
            int current_K = stdmin(KC, K - k);
            size_t panel_stride_B = 2 * T * (size_t)current_K;
            int beta_mode = (k == 0) ? ((beta == cdzero) ? 0 : (beta != cdone ? 1 : 2)) : 2;

            for (int jj = 0; jj < current_N; jj += T) {
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    for (int bc = 0; bc < T; ++bc) {
                        zdouble val = (jj + bc < current_N) ? b[(j + jj + bc) * ldb + k + kk] : cdzero;
                        B_out[kk * 2 * T + bc] = creal(val);
                        B_out[kk * 2 * T + T + bc] = conjb ? -cimag(val) : cimag(val);
                    }
                }
            }
            for (int i = 0; i < M; i += MC) {
                int current_M = stdmin(MC, M - i);
                int M_pad = (current_M + T - 1) & -T;
                size_t panel_stride_A = 2 * T * (size_t)current_K;
                for (int ii = 0; ii < current_M; ii += T) {
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        for (int br = 0; br < T; ++br) {
                            zdouble val = (ii + br < current_M) ? CDMUL(A[(i + ii + br) * lda + k + kk],alpha,conja,0) : cdzero;
                            A_out[kk * 2 * T + br] = creal(val);
                            A_out[kk * 2 * T + T + br] = cimag(val);
                        }
                    }
                }
                for (int jj = 0; jj < N_pad; jj += T) {
                    int current_N_block = stdmin(T, current_N - jj);
                    double *B_ptr = &B_pack[(jj / T) * panel_stride_B];
                    for (int ii = 0; ii < M_pad; ii += T) {
                        int current_M_block = stdmin(T, current_M - ii);
                        double *A_ptr = &A_pack[(ii / T) * panel_stride_A];
                        zdouble *C_ptr = &C[(i + ii) + (j + jj) * ldc];
                        if (current_M_block == T && current_N_block == T) {
                            zgemm_sme_compute_tile(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta);
                        }
                        else {
                            zgemm_sme_compute_tile_mn(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta, current_M_block, current_N_block);
                        }
                    }
                }
            }
        }
        sme_buf_put(pool);
    }
}

static void zgemm_sme_NT(blasint M, blasint N, blasint K, const zdouble alpha, const zdouble *A, blasint lda, const zdouble *b, blasint ldb, const zdouble beta, zdouble *C, blasint ldc, bool conja, bool conjb)
{
    const int T = zgemm_sme_tile_edge();
#if 0
    if (alpha == cdzero || K == 0) {
        if (beta != cdone) {
            for (int j = 0; j < N; ++j) {
                for (int i = 0; i < M; ++i) {
                    C[i + j * ldc] = (beta == cdzero) ? 0.0f : C[i + j * ldc] * beta;
                }
            }
        }
        return;
    }
#endif
    if (alpha == cdzero || K == 0) {
        if (beta == cdzero) {
            for (int j = 0; j < N; ++j) {
                for (int i = 0; i < M; ++i) {
                    C[i + j * ldc] = cdzero;
                }
            }
        } else {
            for (int j = 0; j < N; ++j) {
                for (int i = 0; i < M; ++i) {
                    C[i + j * ldc] *= beta;
                }
            }
        }
        return;
    }


#pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < N; j += NC) {
        /* per thread (and OpenMP task): the panels are never shared between threads */
        void *pool;
        const size_t kc = stdmin(KC, K), nb = kc * (stdmin(NC, N) + 4 * T) * 2, na = kc * (stdmin(MC, M) + 4 * T) * 2;
        double *B_pack = (double *)sme_buf_get((nb + na) * sizeof(double), &pool), *A_pack = B_pack + nb;
        int current_N = stdmin(NC, N - j);
        int N_pad = (current_N + T - 1) & -T;
        for (int k = 0; k < K; k += KC) {
            int current_K = stdmin(KC, K - k);
            size_t panel_stride_B = 2 * T * (size_t)current_K;
            int beta_mode = (k == 0) ? ((beta == cdzero) ? 0 : (beta != cdone ? 1 : 2)) : 2;

            for (int jj = 0; jj < current_N; jj += T) {
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    for (int bc = 0; bc < T; ++bc) {
                        zdouble val = (jj + bc < current_N) ? b[(k + kk) * ldb + j + jj + bc] : cdzero;
                        B_out[kk * 2 * T + bc] = creal(val);
                        B_out[kk * 2 * T + T + bc] = conjb ? -cimag(val) : cimag(val);
                    }
                }
            }
            for (int i = 0; i < M; i += MC) {
                int current_M = stdmin(MC, M - i);
                int M_pad = (current_M + T - 1) & -T;
                size_t panel_stride_A = 2 * T * (size_t)current_K;
                for (int ii = 0; ii < current_M; ii += T) {
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        for (int br = 0; br < T; ++br) {
                            zdouble val = (ii + br < current_M) ? CDMUL(A[(k + kk) * lda + i + ii + br] ,alpha,conja,0) : cdzero;
                            A_out[kk * 2 * T + br] = creal(val);
                            A_out[kk * 2 * T + T + br] = cimag(val);
                        }
                    }
                }
                for (int jj = 0; jj < N_pad; jj += T) {
                    int current_N_block = stdmin(T, current_N - jj);
                    double *B_ptr = &B_pack[(jj / T) * panel_stride_B];
                    for (int ii = 0; ii < M_pad; ii += T) {
                        int current_M_block = stdmin(T, current_M - ii);
                        double *A_ptr = &A_pack[(ii / T) * panel_stride_A];
                        zdouble *C_ptr = &C[(i + ii) + (j + jj) * ldc];
                        if (current_M_block == T && current_N_block == T) {
                            zgemm_sme_compute_tile(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta);
                        }
                        else {
                            zgemm_sme_compute_tile_mn(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta, current_M_block, current_N_block);
                        }
                    }
                }
            }
        }
        sme_buf_put(pool);
    }
}

static void zgemm_sme_TT(int M, int N, int K, const zdouble alpha, const zdouble *A, int lda, const zdouble *b, int ldb, const zdouble beta, zdouble *C, int ldc, bool conja, bool conjb)
{
    const int T = zgemm_sme_tile_edge();
    if (alpha == cdzero || K == 0) {
        if (beta != cdone) {
            for (int j = 0; j < N; ++j) {
                for (int i = 0; i < M; ++i) {
                    C[i + j * ldc] = (beta == cdzero) ? 0.0f : C[i + j * ldc] * beta;
                }
            }
        }
        return;
    }

#pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < N; j += NC) {
        /* per thread (and OpenMP task): the panels are never shared between threads */
        void *pool;
        const size_t kc = stdmin(KC, K), nb = kc * (stdmin(NC, N) + 4 * T) * 2, na = kc * (stdmin(MC, M) + 4 * T) * 2;
        double *B_pack = (double *)sme_buf_get((nb + na) * sizeof(double), &pool), *A_pack = B_pack + nb;
        int current_N = stdmin(NC, N - j);
        int N_pad = (current_N + T - 1) & -T;
        for (int k = 0; k < K; k += KC) {
            int current_K = stdmin(KC, K - k);
            size_t panel_stride_B = 2 * T * (size_t)current_K;
            int beta_mode = (k == 0) ? ((beta == cdzero) ? 0 : (beta != cdone ? 1 : 2)) : 2;

            for (int jj = 0; jj < current_N; jj += T) {
                double *__restrict B_out = &B_pack[(jj / T) * panel_stride_B];
                for (int kk = 0; kk < current_K; ++kk) {
                    for (int bc = 0; bc < T; ++bc) {
                        zdouble val = (jj + bc < current_N) ? b[(k + kk) * ldb + j + jj + bc] : cdzero;
                        B_out[kk * 2 * T + bc] = creal(val);
                        B_out[kk * 2 * T + T + bc] = conjb ? -cimag(val) : cimag(val);
                    }
                }
            }
            for (int i = 0; i < M; i += MC) {
                int current_M = stdmin(MC, M - i);
                int M_pad = (current_M + T - 1) & -T;
                size_t panel_stride_A = 2 * T * (size_t)current_K;
                for (int ii = 0; ii < current_M; ii += T) {
                    double *__restrict A_out = &A_pack[(ii / T) * panel_stride_A];
                    for (int kk = 0; kk < current_K; ++kk) {
                        for (int br = 0; br < T; ++br) {
                            zdouble val = (ii + br < current_M) ? CDMUL(A[(i + ii + br) * lda + k + kk],alpha,conja,0) : cdzero;
                            A_out[kk * 2 * T + br] = creal(val);
                            A_out[kk * 2 * T + T + br] = cimag(val);
                        }
                    }
                }
                for (int jj = 0; jj < N_pad; jj += T) {
                    int current_N_block = stdmin(T, current_N - jj);
                    double *B_ptr = &B_pack[(jj / T) * panel_stride_B];
                    for (int ii = 0; ii < M_pad; ii += T) {
                        int current_M_block = stdmin(T, current_M - ii);
                        double *A_ptr = &A_pack[(ii / T) * panel_stride_A];
                        zdouble *C_ptr = &C[(i + ii) + (j + jj) * ldc];
                        if (current_M_block == T && current_N_block == T) {
                            zgemm_sme_compute_tile(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta);
                        }
                        else {
                            zgemm_sme_compute_tile_mn(current_K, A_ptr, B_ptr, C_ptr, ldc, beta_mode, &beta, current_M_block, current_N_block);
                        }
                    }
                }
            }
        }
        sme_buf_put(pool);
    }
}

void CNAME(const char *transa, const char *transb, const BLASLONG m, const BLASLONG n, const BLASLONG k, const double alpha_r, const double alpha_i, const double *a, const BLASLONG lda, const double *b, const BLASLONG ldb, const double beta_r, const double beta_i, double *c, const BLASLONG ldc)
{
zdouble alpha=zdouble_make(alpha_r,alpha_i);
zdouble beta=zdouble_make(beta_r,beta_i);

    bool trans_a = (*transa == 'T' || *transa == 't' || *transa == 'C' || *transa == 'c');
    bool trans_b = (*transb == 'T' || *transb == 't' || *transb == 'C' || *transb == 'c');
    SME_KEEP_FPSR;
    if (!trans_a && !trans_b) {
	bool conja = (*transa == 'R' || *transa == 'r');
	bool conjb = (*transb == 'R' || *transb == 'r');
        zgemm_sme_NN(m, n, k, alpha, (const zdouble*)a, lda, (const zdouble*)b, ldb, beta, (zdouble*)c, ldc, conja, conjb);
    }
    else if (trans_a && !trans_b) {
	bool conja = (*transa == 'C' || *transa == 'c');
	bool conjb = (*transb == 'R' || *transb == 'r');
        zgemm_sme_TN(m, n, k, alpha, (const zdouble*)a, lda, (const zdouble*)b, ldb, beta, (zdouble*)c, ldc, conja, conjb);
    }
    else if (!trans_a && trans_b) {
	bool conja = (*transa == 'R' || *transa == 'r');
	bool conjb = (*transb == 'C' || *transb == 'c');
        zgemm_sme_NT(m, n, k, alpha, (const zdouble*)a, lda, (const zdouble*)b, ldb, beta, (zdouble*)c, ldc, conja, conjb);
    }
    else {
	bool conja = (*transa == 'C' || *transa == 'c');
	bool conjb = (*transb == 'C' || *transb == 'c');
        zgemm_sme_TT(m, n, k, alpha, (const zdouble*)a, lda, (const zdouble*)b, ldb, beta, (zdouble*)c, ldc, conja, conjb);
    }
}

