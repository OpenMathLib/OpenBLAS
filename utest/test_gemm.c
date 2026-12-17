#include "openblas_utest.h"
#include <cblas.h>

#ifndef NAN
#define NAN 0.0/0.0
#endif
#ifndef INFINITY
#define INFINITY 1.0/0.0
#endif

/* With alpha == 0 the reference GEMM never references A or B, so
 * non-finite values there must not reach C. */

#define GEMM_ALPHA0(CBLAS, TYPE, TA, TB, M, N, K, BETA)             \
    do {                                                                    \
        static TYPE a[64 * 64], b[64 * 64], c[64 * 64];                     \
        int i;                                                              \
        for (i = 0; i < 64 * 64; i++) {                                     \
            a[i] = (i & 1) ? NAN : INFINITY;                                \
            b[i] = (i & 1) ? INFINITY : NAN;                                \
            c[i] = 3.0;                                                     \
        }                                                                   \
        CBLAS(CblasColMajor, TA, TB, M, N, K, 0.0, a, 64, b, 64, BETA,      \
              c, 64);                                                       \
        for (i = 0; i < N; i++) {                                           \
            int j;                                                          \
            for (j = 0; j < M; j++)                                         \
                ASSERT_TRUE(c[i * 64 + j] == (BETA) * 3.0);                 \
        }                                                                   \
    } while (0)

/* Above the SME2 split threshold of 2^22 multiply-adds, with a tail of one
 * row or column in both precisions (1153 = 18 * 64 + 1). Small integers keep
 * the reference exact; beta = 2 shows a part that was done twice. */

#define GEMM_SPLIT(CBLAS, TYPE, M, N, K)                                    \
    do {                                                                    \
        static TYPE a[(M) * (K)], b[(K) * (N)], c[(M) * (N)];               \
        int i, j, l;                                                        \
        for (i = 0; i < (M) * (K); i++) a[i] = (TYPE)(i % 7 - 3);          \
        for (i = 0; i < (K) * (N); i++) b[i] = (TYPE)(i % 5 - 2);          \
        for (i = 0; i < (M) * (N); i++) c[i] = 1024;                        \
        CBLAS(CblasColMajor, CblasNoTrans, CblasNoTrans, M, N, K, 1.0, a,   \
              M, b, K, 2.0, c, M);                                          \
        for (j = 0; j < (N); j++)                                           \
            for (i = 0; i < (M); i++) {                                     \
                TYPE sum = 2048;                                            \
                for (l = 0; l < (K); l++)                                   \
                    sum += a[i + l * (M)] * b[l + j * (K)];                 \
                ASSERT_TRUE(c[i + j * (M)] == sum);                         \
            }                                                               \
    } while (0)

#ifdef BUILD_DOUBLE

CTEST(dgemm, alpha_zero_nonfinite_ab_nn)
{
    GEMM_ALPHA0(cblas_dgemm, double, CblasNoTrans, CblasNoTrans, 17, 19, 23, 1.0);
}

CTEST(dgemm, alpha_zero_nonfinite_ab_nt)
{
    GEMM_ALPHA0(cblas_dgemm, double, CblasNoTrans, CblasTrans, 17, 19, 23, 1.0);
}

CTEST(dgemm, alpha_zero_nonfinite_ab_tn)
{
    GEMM_ALPHA0(cblas_dgemm, double, CblasTrans, CblasNoTrans, 8, 9, 40, 1.0);
}

CTEST(dgemm, alpha_zero_nonfinite_ab_tt)
{
    GEMM_ALPHA0(cblas_dgemm, double, CblasTrans, CblasTrans, 17, 19, 23, 1.0);
}

CTEST(dgemm, alpha_zero_nonfinite_ab_beta2)
{
    GEMM_ALPHA0(cblas_dgemm, double, CblasNoTrans, CblasNoTrans, 17, 19, 23, 2.0);
}

CTEST(dgemm, alpha_zero_nonfinite_ab_beta0)
{
    GEMM_ALPHA0(cblas_dgemm, double, CblasNoTrans, CblasNoTrans, 17, 19, 23, 0.0);
}

CTEST(dgemm, split)
{
    GEMM_SPLIT(cblas_dgemm, double, 1153, 65, 64);
    GEMM_SPLIT(cblas_dgemm, double, 65, 1153, 64);
}

#endif

#ifdef BUILD_SINGLE

CTEST(sgemm, alpha_zero_nonfinite_ab_nn)
{
    GEMM_ALPHA0(cblas_sgemm, float, CblasNoTrans, CblasNoTrans, 17, 19, 23, 1.0f);
}

CTEST(sgemm, alpha_zero_nonfinite_ab_nt)
{
    GEMM_ALPHA0(cblas_sgemm, float, CblasNoTrans, CblasTrans, 17, 19, 23, 1.0f);
}

CTEST(sgemm, alpha_zero_nonfinite_ab_tn)
{
    GEMM_ALPHA0(cblas_sgemm, float, CblasTrans, CblasNoTrans, 8, 9, 40, 1.0f);
}

CTEST(sgemm, alpha_zero_nonfinite_ab_tt)
{
    GEMM_ALPHA0(cblas_sgemm, float, CblasTrans, CblasTrans, 17, 19, 23, 1.0f);
}

CTEST(sgemm, alpha_zero_nonfinite_ab_beta2)
{
    GEMM_ALPHA0(cblas_sgemm, float, CblasNoTrans, CblasNoTrans, 17, 19, 23, 2.0f);
}

CTEST(sgemm, alpha_zero_nonfinite_ab_beta0)
{
    GEMM_ALPHA0(cblas_sgemm, float, CblasNoTrans, CblasNoTrans, 17, 19, 23, 0.0f);
}

CTEST(sgemm, split)
{
    GEMM_SPLIT(cblas_sgemm, float, 1153, 65, 64);
    GEMM_SPLIT(cblas_sgemm, float, 65, 1153, 64);
}

/* Exercise small-matrix NN SGEMM fast paths (16x4, 8x8, 8x4, 4x4, and tails)
 * across ColMajor/RowMajor, beta==0 and beta!=0, non-tight leading dims,
 * and K mod 4 remainders. */
CTEST(sgemm, small_matrix_nn)
{
    static const int shapes[][3] = {
        {1, 1, 1}, {3, 5, 7}, {4, 4, 5}, {7, 9, 11},
        {8, 8, 8}, {8, 12, 13}, {15, 15, 15}, {16, 16, 16},
        {17, 19, 23}, {24, 11, 17}, {32, 32, 32}, {33, 29, 37},
        {64, 64, 64}
    };
    static float a[72 * 72], b[72 * 72], c[72 * 72], cref[72 * 72];
    int s, ord, bcase;
    int nshapes = (int)(sizeof(shapes) / sizeof(shapes[0]));

    for (s = 0; s < nshapes; s++) {
        int m = shapes[s][0];
        int n = shapes[s][1];
        int k = shapes[s][2];
        float alpha = 1.25f;

        for (ord = 0; ord < 2; ord++) {
            CBLAS_ORDER order = (ord == 0) ? CblasColMajor : CblasRowMajor;
            int lda = (order == CblasColMajor) ? (m + 3) : (k + 3);
            int ldb = (order == CblasColMajor) ? (k + 5) : (n + 5);
            int ldc = (order == CblasColMajor) ? (m + 7) : (n + 7);
            int rows_a = (order == CblasColMajor) ? k : m;
            int cols_a = (order == CblasColMajor) ? lda : lda;
            int rows_b = (order == CblasColMajor) ? n : k;
            int rows_c = (order == CblasColMajor) ? n : m;

            for (bcase = 0; bcase < 2; bcase++) {
                float beta = (bcase == 0) ? 0.0f : -0.75f;
                int i, j, p;

                for (i = 0; i < rows_a * cols_a; i++)
                    a[i] = (float)((i * 17 + 3) % 29 - 14) * 0.125f;
                for (i = 0; i < rows_b * ldb; i++)
                    b[i] = (float)((i * 13 + 7) % 23 - 11) * 0.125f;
                for (i = 0; i < rows_c * ldc; i++) {
                    c[i] = (float)((i * 11 + 5) % 19 - 9) * 0.25f;
                    cref[i] = c[i];
                }

                cblas_sgemm(order, CblasNoTrans, CblasNoTrans,
                            m, n, k, alpha, a, lda, b, ldb, beta, c, ldc);

                for (i = 0; i < m; i++) {
                    for (j = 0; j < n; j++) {
                        double sum = 0.0;
                        double ref;
                        int idx;
                        for (p = 0; p < k; p++) {
                            float av = (order == CblasColMajor) ? a[p * lda + i] : a[i * lda + p];
                            float bv = (order == CblasColMajor) ? b[j * ldb + p] : b[p * ldb + j];
                            sum += (double)av * (double)bv;
                        }
                        idx = (order == CblasColMajor) ? (j * ldc + i) : (i * ldc + j);
                        ref = (bcase == 0) ? ((double)alpha * sum)
                                           : ((double)beta * (double)cref[idx] + (double)alpha * sum);
                        ASSERT_DBL_NEAR_TOL(ref, (double)c[idx], 1e-3);
                    }
                }
            }
        }
    }
}

#endif
