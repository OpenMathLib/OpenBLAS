/*****************************************************************************
Copyright (c) 2023, The OpenBLAS Project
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
      derived from this software without specific prior written
      permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE
USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

**********************************************************************************/

#include "utest/openblas_utest.h"
#include "common.h"

#define N 100
#define M 100

struct DATA_CGEADD {
    float a_test[M * N * 2];
    float c_test[M * N * 2];
    float c_verify[M * N * 2];
};

#ifdef BUILD_COMPLEX
static struct DATA_CGEADD data_cgeadd;

/**
 * cgeadd reference implementation
 *
 * param m - number of rows of A and C
 * param n - number of columns of A and C
 * param alpha - scaling factor for matrix A
 * param aptr - refer to matrix A
 * param lda - leading dimension of A
 * param beta - scaling factor for matrix C
 * param cptr - refer to matrix C
 * param ldc - leading dimension of C
 * param transa - Traspose of A
 * param transc - Transpose of C
 */
static void cgeadd_trusted(blasint m, blasint n, float *alpha, float *aptr,
                           blasint lda, float *beta, float *cptr, blasint ldc,
                            OPENBLAS_CONST enum CBLAS_TRANSPOSE transa, 
                           OPENBLAS_CONST enum CBLAS_TRANSPOSE transc)
{
    blasint i;
     blasint inc_a = (transa == CblasTrans) ? lda : 1;
    blasint inc_c = (transc == CblasTrans) ? ldc : 1;

 
    blasint step_a = (transa == CblasTrans) ? 1 : lda;
    blasint step_c = (transc == CblasTrans) ? 1 : ldc;

    for (i = 0; i < n; i++)
    {
        BLASFUNC(caxpby)(&m, alpha, aptr, &inc_a, beta, cptr, &inc_c);
         aptr += step_a*2;
        cptr += step_c*2;
    }
}

/**
 * Test cgeadd by comparing it against reference
 * Compare with the following options:
 *
 * param api - specifies Fortran or C API
 * param order - specifies whether A and C stored in
 * row-major order or column-major order
 * param m - number of rows of A and C
 * param n - number of columns of A and C
 * param alpha - scaling factor for matrix A
 * param lda - leading dimension of A
 * param beta - scaling factor for matrix C
 * param ldc - leading dimension of C
 * return norm of differences
 */
static float check_cgeadd(char api, OPENBLAS_CONST enum CBLAS_ORDER order,
                         OPENBLAS_CONST enum CBLAS_TRANSPOSE transa, 
                        OPENBLAS_CONST enum CBLAS_TRANSPOSE transc,
                          blasint m, blasint n, float *alpha, blasint lda,
                          float *beta, blasint ldc)
{
    blasint i;
    blasint cols = m, rows = n;

    if (order == CblasRowMajor)
    {
        rows = m;
        cols = n;
    }

    // Fill matrix A, C
    srand_generate(data_cgeadd.a_test, lda * rows * 2);
    srand_generate(data_cgeadd.c_test, ldc * rows * 2);

    // Copy matrix C for cgeadd
    for (i = 0; i < ldc * rows * 2; i++)
        data_cgeadd.c_verify[i] = data_cgeadd.c_test[i];

    cgeadd_trusted(cols, rows, alpha, data_cgeadd.a_test, lda,
                   beta, data_cgeadd.c_verify, ldc,transa, transc);

    if (api == 'F'){

              char transa_f = (transa == CblasTrans) ? 'T' : 'N';
        char transc_f = (transc == CblasTrans) ? 'T' : 'N';
        BLASFUNC(cgeadd)(&m, &n, alpha, data_cgeadd.a_test, &lda,
                         beta, data_cgeadd.c_test, &ldc,&transa_f, &transc_f);

    }
#ifndef NO_CBLAS
    else
        cblas_cgeadd(order,transa,transc, m, n, alpha, data_cgeadd.a_test, lda,
                     beta, data_cgeadd.c_test, ldc);
#endif

    // Find the differences between output matrix caculated by cgeadd and sgemm
    return smatrix_difference(data_cgeadd.c_test, data_cgeadd.c_verify, cols, rows, ldc*2);
}

/**
 * Check if error function was called with expected function name
 * and param info
 *
 * param api - specifies Fortran or C API
 * param order - specifies whether A and C stored in
 * row-major order or column-major order
 * param m - number of rows of A and C
 * param n - number of columns of A and C
 * param lda - leading dimension of A
 * param ldc - leading dimension of C
 * param expected_info - expected invalid parameter number in cgeadd
 * return TRUE if everything is ok, otherwise FALSE
 */
static int check_badargs(char api, OPENBLAS_CONST enum CBLAS_ORDER order,
                         OPENBLAS_CONST enum CBLAS_TRANSPOSE transa,
                            OPENBLAS_CONST enum CBLAS_TRANSPOSE transc,
                         blasint m, blasint n, blasint lda,
                         blasint ldc, int expected_info)
{
    float alpha[] = {1.0f, 1.0f};
    float beta[] = {1.0f, 1.0f};

    set_xerbla("CGEADD ", expected_info);

    if (api == 'F'){
                   char transa_f = (transa == CblasTrans) ? 'T' : 'N';
    char transc_f = (transc == CblasTrans) ? 'T' : 'N';
        BLASFUNC(cgeadd)(&m, &n, alpha, data_cgeadd.a_test, &lda,
                         beta, data_cgeadd.c_test, &ldc,&transa_f, &transc_f);

    }

#ifndef NO_CBLAS
    else 
        cblas_cgeadd(order,transa, transc, m, n, alpha, data_cgeadd.a_test, lda,
                 beta, data_cgeadd.c_test, ldc);
#endif

    return check_error();
}

/**
 * Fortran API specific test
 * Test cgeadd by comparing it against sgemm
 * with the following options:
 *
 * For A number of rows is 100, number of colums is 100
 * For C number of rows is 100, number of colums is 100
 */
CTEST(cgeadd, matrix_n_100_m_100)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = N;
    blasint m = M;

    blasint lda = m;
    blasint ldc = m;

    float alpha[] = {3.0f, 2.0f};
    float beta[] = {1.0f, 3.0f};

    float norm = check_cgeadd('F', order,CblasNoTrans, CblasNoTrans,m, n, alpha, lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * Fortran API specific test
 * Test cgeadd by comparing it against sgemm
 * with the following options:
 *
 * For A number of rows is 100, number of colums is 100
 * For C number of rows is 100, number of colums is 100
 * Scalar alpha is zero (operation is C:=beta*C)
 */
CTEST(cgeadd, matrix_n_100_m_100_alpha_zero)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = N;
    blasint m = M;

    blasint lda = m;
    blasint ldc = m;

    float alpha[] = {0.0f, 0.0f};
    float beta[] = {2.5f, 1.0f};

    float norm = check_cgeadd('F', order,CblasNoTrans, CblasNoTrans,  m, n, alpha, lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * Fortran API specific test
 * Test cgeadd by comparing it against sgemm
 * with the following options:
 *
 * For A number of rows is 100, number of colums is 100
 * For C number of rows is 100, number of colums is 100
 * Scalar beta is zero (operation is C:=alpha*A)
 */
CTEST(cgeadd, matrix_n_100_m_100_beta_zero)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = N;
    blasint m = M;

    blasint lda = m;
    blasint ldc = m;

    float alpha[] = {3.0f, 1.5f};
    float beta[] = {0.0f, 0.0f};

    float norm = check_cgeadd('F', order,CblasNoTrans, CblasNoTrans,  m, n, alpha, lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * Fortran API specific test
 * Test cgeadd by comparing it against sgemm
 * with the following options:
 *
 * For A number of rows is 100, number of colums is 100
 * For C number of rows is 100, number of colums is 100
 * Scalars alpha, beta is zero (operation is C:= 0)
 */
CTEST(cgeadd, matrix_n_100_m_100_alpha_beta_zero)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = N;
    blasint m = M;

    blasint lda = m;
    blasint ldc = m;

    float alpha[] = {0.0f, 0.0f};
    float beta[] = {0.0f, 0.0f};

    float norm = check_cgeadd('F', order,CblasNoTrans, CblasNoTrans,  m, n, alpha, lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * Fortran API specific test
 * Test cgeadd by comparing it against sgemm
 * with the following options:
 *
 * For A number of rows is 50, number of colums is 100
 * For C number of rows is 50, number of colums is 100
 */
CTEST(cgeadd, matrix_n_100_m_50)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = N;
    blasint m = M / 2;

    blasint lda = m;
    blasint ldc = m;

    float alpha[] = {1.0f, 1.0f};
    float beta[] = {1.0f, 1.0f};

    float norm = check_cgeadd('F', order,CblasNoTrans, CblasNoTrans,  m, n, alpha, lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * Fortran API specific test
 * Test error function for an invalid param n -
 * number of columns of A and C
 * Must be at least zero.
 */
CTEST(cgeadd, xerbla_n_invalid)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = INVALID;
    blasint m = 1;

    blasint lda = m;
    blasint ldc = m;

    int expected_info = 2;

    int passed = check_badargs('F', order,CblasNoTrans, CblasNoTrans,  m, n, lda, ldc, expected_info);
    ASSERT_EQUAL(TRUE, passed);
}

/**
 * Fortran API specific tests
 * Test error function for an invalid param m -
 * number of rows of A and C
 * Must be at least zero.
 */
CTEST(cgeadd, xerbla_m_invalid)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = 1;
    blasint m = INVALID;

    blasint lda = 1;
    blasint ldc = 1;

    int expected_info = 1;

    int passed = check_badargs('F', order,CblasNoTrans, CblasNoTrans,  m, n, lda, ldc, expected_info);
    ASSERT_EQUAL(TRUE, passed);
}

/**
 * Fortran API specific test
 * Test error function for an invalid param lda -
 * specifies the leading dimension of A. Must be at least MAX(1, m).
 */
CTEST(cgeadd, xerbla_lda_invalid)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = 1;
    blasint m = 1;

    blasint lda = INVALID;
    blasint ldc = 1;

    int expected_info = 5;

    int passed = check_badargs('F', order,CblasNoTrans, CblasNoTrans,  m, n, lda, ldc, expected_info);
    ASSERT_EQUAL(TRUE, passed);
}

/**
 * Fortran API specific test
 * Test error function for an invalid param ldc -
 * specifies the leading dimension of C. Must be at least MAX(1, m).
 */
CTEST(cgeadd, xerbla_ldc_invalid)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = 1;
    blasint m = 1;

    blasint lda = 1;
    blasint ldc = INVALID;

    int expected_info = 8;

    int passed = check_badargs('F', order,CblasNoTrans, CblasNoTrans,  m, n, lda, ldc, expected_info);
    ASSERT_EQUAL(TRUE, passed);
}

/**
 * Fortran API specific test
 * Check if n - number of columns of A, C equal zero.
 */
CTEST(cgeadd, n_zero)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = 0;
    blasint m = 1;

    blasint lda = 1;
    blasint ldc = 1;

    float alpha[] = {1.0f, 1.0f};
    float beta[] = {1.0f, 1.0f};

    float norm = check_cgeadd('F', order,CblasNoTrans, CblasNoTrans,  m, n, alpha, lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * Fortran API specific test
 * Check if m - number of rows of A and C equal zero.
 */
CTEST(cgeadd, m_zero)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = 1;
    blasint m = 0;

    blasint lda = 1;
    blasint ldc = 1;

    float alpha[] = {1.0f, 1.0f};
    float beta[] = {1.0f, 1.0f};

    float norm = check_cgeadd('F', order,CblasNoTrans, CblasNoTrans,  m, n, alpha, lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}
#ifndef NO_CBLAS
/**
 * C API specific test
 * Test cgeadd by comparing it against sgemm
 * with the following options:
 *
 * c api option order is column-major order
 * For A number of rows is 100, number of colums is 100
 * For C number of rows is 100, number of colums is 100
 */
CTEST(cgeadd, c_api_matrix_n_100_m_100)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = N;
    blasint m = M;

    blasint lda = m;
    blasint ldc = m;

    float alpha[] = {2.0f, 1.0f};
    float beta[] = {1.0f, 3.0f};

    float norm = check_cgeadd('C', order,CblasNoTrans, CblasNoTrans,  m, n, alpha,
                                    lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * C API specific test
 * Test cgeadd by comparing it against sgemm
 * with the following options:
 *
 * c api option order is row-major order
 * For A number of rows is 100, number of colums is 100
 * For C number of rows is 100, number of colums is 100
 */
CTEST(cgeadd, c_api_matrix_n_100_m_100_row_major)
{
    CBLAS_ORDER order = CblasRowMajor;

    blasint n = N;
    blasint m = M;

    blasint lda = m;
    blasint ldc = m;

    float alpha[] = {4.0f, 1.5f};
    float beta[] = {2.0f, 1.0f};

    float norm = check_cgeadd('C', order,CblasNoTrans, CblasNoTrans,  m, n, alpha,
                                    lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * C API specific test
 * Test cgeadd by comparing it against sgemm
 * with the following options:
 *
 * c api option order is row-major order
 * For A number of rows is 50, number of colums is 100
 * For C number of rows is 50, number of colums is 100
 */
CTEST(cgeadd, c_api_matrix_n_50_m_100_row_major)
{
    CBLAS_ORDER order = CblasRowMajor;

    blasint n = N / 2;
    blasint m = M;

    blasint lda = n;
    blasint ldc = n;

    float alpha[] = {3.0f, 2.5f};
    float beta[] = {1.0f, 2.0f};

    float norm = check_cgeadd('C', order,CblasNoTrans, CblasNoTrans,  m, n, alpha,
                                    lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * C API specific test
 * Test cgeadd by comparing it against sgemm
 * with the following options:
 *
 * c api option order is column-major order
 * For A number of rows is 100, number of colums is 100
 * For C number of rows is 100, number of colums is 100
 * Scalar alpha is zero (operation is C:=beta*C)
 */
CTEST(cgeadd, c_api_matrix_n_100_m_100_alpha_zero)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = N;
    blasint m = M;

    blasint lda = m;
    blasint ldc = m;

    float alpha[] = {0.0f, 0.0f};
    float beta[] = {1.0f, 1.0f};

    float norm = check_cgeadd('C', order,CblasNoTrans, CblasNoTrans,  m, n, alpha,
                                    lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * C API specific test
 * Test cgeadd by comparing it against sgemm
 * with the following options:
 *
 * c api option order is column-major order
 * For A number of rows is 100, number of colums is 100
 * For C number of rows is 100, number of colums is 100
 * Scalar beta is zero (operation is C:=alpha*A)
 */
CTEST(cgeadd, c_api_matrix_n_100_m_100_beta_zero)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = N;
    blasint m = M;

    blasint lda = m;
    blasint ldc = m;

    float alpha[] = {3.0f, 1.5f};
    float beta[] = {0.0f, 0.0f};

    float norm = check_cgeadd('C', order,CblasNoTrans, CblasNoTrans,  m, n, alpha,
                                    lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * C API specific test
 * Test cgeadd by comparing it against sgemm
 * with the following options:
 *
 * c api option order is column-major order
 * For A number of rows is 100, number of colums is 100
 * For C number of rows is 100, number of colums is 100
 * Scalars alpha, beta is zero (operation is C:= 0)
 */
CTEST(cgeadd, c_api_matrix_n_100_m_100_alpha_beta_zero)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = N;
    blasint m = M;

    blasint lda = m;
    blasint ldc = m;

    float alpha[] = {0.0f, 0.0f};
    float beta[] = {0.0f, 0.0f};

    float norm = check_cgeadd('C', order,CblasNoTrans, CblasNoTrans,  m, n, alpha,
                                    lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * C API specific test
 * Test cgeadd by comparing it against sgemm
 * with the following options:
 *
 * For A number of rows is 50, number of colums is 100
 * For C number of rows is 50, number of colums is 100
 */
CTEST(cgeadd, c_api_matrix_n_100_m_50)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = N;
    blasint m = M / 2;

    blasint lda = m;
    blasint ldc = m;

    float alpha[] = {2.0f, 3.0f};
    float beta[] = {2.0f, 4.0f};

    float norm = check_cgeadd('C', order,CblasNoTrans, CblasNoTrans,  m, n, alpha,
                                    lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * C API specific test
 * Test error function for an invalid param order -
 * specifies whether A and C stored in
 * row-major order or column-major order
 */
CTEST(cgeadd, c_api_xerbla_invalid_order)
{
    CBLAS_ORDER order = INVALID;

    blasint n = 1;
    blasint m = 1;

    blasint lda = 1;
    blasint ldc = 1;

    int expected_info = 0;

    int passed = check_badargs('C', order,CblasNoTrans, CblasNoTrans,  m, n, lda, ldc, expected_info);
    ASSERT_EQUAL(TRUE, passed);
}

/**
 * C API specific test
 * Test error function for an invalid param n -
 * number of columns of A and C.
 * Must be at least zero.
 *
 * c api option order is column-major order
 */
CTEST(cgeadd, c_api_xerbla_n_invalid)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = INVALID;
    blasint m = 1;

    blasint lda = 1;
    blasint ldc = 1;

    int expected_info = 2;

    int passed = check_badargs('C', order,CblasNoTrans, CblasNoTrans,  m, n, lda, ldc, expected_info);
    ASSERT_EQUAL(TRUE, passed);
}

/**
 * C API specific test
 * Test error function for an invalid param n -
 * number of columns of A and C.
 * Must be at least zero.
 *
 * c api option order is row-major order
 */
CTEST(cgeadd, c_api_xerbla_n_invalid_row_major)
{
    CBLAS_ORDER order = CblasRowMajor;

    blasint n = INVALID;
    blasint m = 1;

    blasint lda = 1;
    blasint ldc = 1;

    int expected_info = 2;

    int passed = check_badargs('C', order,CblasNoTrans, CblasNoTrans,  m, n, lda, ldc, expected_info);
    ASSERT_EQUAL(TRUE, passed);
}

/**
 * C API specific test
 * Test error function for an invalid param m -
 * number of rows of A and C
 * Must be at least zero.
 *
 * c api option order is column-major order
 */
CTEST(cgeadd, c_api_xerbla_m_invalid)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = 1;
    blasint m = INVALID;

    blasint lda = 1;
    blasint ldc = 1;

    int expected_info = 1;

    int passed = check_badargs('C', order,CblasNoTrans, CblasNoTrans,  m, n, lda, ldc, expected_info);
    ASSERT_EQUAL(TRUE, passed);
}

/**
 * C API specific test
 * Test error function for an invalid param m -
 * number of rows of A and C
 * Must be at least zero.
 *
 * c api option order is row-major order
 */
CTEST(cgeadd, c_api_xerbla_m_invalid_row_major)
{
    CBLAS_ORDER order = CblasRowMajor;

    blasint n = 1;
    blasint m = INVALID;

    blasint lda = 1;
    blasint ldc = 1;

    int expected_info = 1;

    int passed = check_badargs('C', order,CblasNoTrans, CblasNoTrans,  m, n, lda, ldc, expected_info);
    ASSERT_EQUAL(TRUE, passed);
}

/**
 * C API specific test
 * Test error function for an invalid param lda -
 * specifies the leading dimension of A. Must be at least MAX(1, m).
 *
 * c api option order is column-major order
 */
CTEST(cgeadd, c_api_xerbla_lda_invalid)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = 1;
    blasint m = 1;

    blasint lda = INVALID;
    blasint ldc = 1;

    int expected_info = 5;

    int passed = check_badargs('C', order,CblasNoTrans, CblasNoTrans,  m, n, lda, ldc, expected_info);
    ASSERT_EQUAL(TRUE, passed);
}

/**
 * C API specific test
 * Test error function for an invalid param lda -
 * specifies the leading dimension of A. Must be at least MAX(1, m).
 *
 * c api option order is row-major order
 */
CTEST(cgeadd, c_api_xerbla_lda_invalid_row_major)
{
    CBLAS_ORDER order = CblasRowMajor;

    blasint n = 1;
    blasint m = 1;

    blasint lda = INVALID;
    blasint ldc = 1;

    int expected_info = 5;

    int passed = check_badargs('C', order,CblasNoTrans, CblasNoTrans,  m, n, lda, ldc, expected_info);
    ASSERT_EQUAL(TRUE, passed);
}

/**
 * C API specific test
 * Test error function for an invalid param ldc -
 * specifies the leading dimension of C. Must be at least MAX(1, m).
 *
 * c api option order is column-major order
 */
CTEST(cgeadd, c_api_xerbla_ldc_invalid)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = 1;
    blasint m = 1;

    blasint lda = 1;
    blasint ldc = INVALID;

    int expected_info = 8;

    int passed = check_badargs('C', order,CblasNoTrans, CblasNoTrans,  m, n, lda, ldc, expected_info);
    ASSERT_EQUAL(TRUE, passed);
}

/**
 * C API specific test
 * Test error function for an invalid param ldc -
 * specifies the leading dimension of C. Must be at least MAX(1, m).
 *
 * c api option order is row-major order
 */
CTEST(cgeadd, c_api_xerbla_ldc_invalid_row_major)
{
    CBLAS_ORDER order = CblasRowMajor;

    blasint n = 1;
    blasint m = 1;

    blasint lda = 1;
    blasint ldc = INVALID;

    int expected_info = 8;

    int passed = check_badargs('C', order,CblasNoTrans, CblasNoTrans,  m, n, lda, ldc, expected_info);
    ASSERT_EQUAL(TRUE, passed);
}

/**
 * C API specific test
 * Check if n - number of columns of A, C equal zero.
 *
 * c api option order is column-major order
 */
CTEST(cgeadd, c_api_n_zero)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = 0;
    blasint m = 1;

    blasint lda = 1;
    blasint ldc = 1;

    float alpha[] = {1.0f, 1.0f};
    float beta[] = {1.0f, 1.0f};

    float norm = check_cgeadd('C', order,CblasNoTrans, CblasNoTrans,  m, n, alpha,
                                    lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}

/**
 * C API specific test
 * Check if m - number of rows of A and C equal zero.
 *
 * c api option order is column-major order
 */
CTEST(cgeadd, c_api_m_zero)
{
    CBLAS_ORDER order = CblasColMajor;

    blasint n = 1;
    blasint m = 0;

    blasint lda = 1;
    blasint ldc = 1;

    float alpha[] = {1.0f, 1.0f};
    float beta[] = {1.0f, 1.0f};

    float norm = check_cgeadd('C', order,CblasNoTrans, CblasNoTrans,  m, n, alpha,
                                    lda, beta, ldc);

    ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}


CTEST(cgeadd, c_api_matrix_2x2_transA) {
  blasint m = 2;
  blasint n = 2;
  blasint lda = 2;
  blasint ldc = 2;

  float alpha[] = {1.0f, 0.0f};
  float beta[]  = {0.0f, 0.0f};

  float a_test[8] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f};

  float c_test[8]   = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
  float c_verify[8] = {1.0f, 2.0f, 5.0f, 6.0f, 3.0f, 4.0f, 7.0f, 8.0f};

  cblas_cgeadd(CblasColMajor, CblasTrans, CblasNoTrans, m, n, alpha, a_test,
               lda, beta, c_test, ldc);

  blasint i;
  for (i = 0; i < 8; i++) {
    ASSERT_DBL_NEAR_TOL(c_verify[i], c_test[i], SINGLE_EPS);
  }
}

/**
 * Custom C API specific test
 * Test BOTH transposed (C^T = A^T) with a simple 2x2 complex float matrix
 */
CTEST(cgeadd, c_api_matrix_2x2_transA_transC) {
  blasint m = 2;
  blasint n = 2;
  blasint lda = 2;
  blasint ldc = 2;

  float alpha[] = {1.0f, 0.0f};
  float beta[]  = {0.0f, 0.0f};

  float a_test[8] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f};

  float c_test[8]   = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
  float c_verify[8] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f};

  cblas_cgeadd(CblasColMajor, CblasTrans, CblasTrans, m, n, alpha, a_test, lda,
               beta, c_test, ldc);

  blasint i;
  for (i = 0; i < 8; i++) {
    ASSERT_DBL_NEAR_TOL(c_verify[i], c_test[i], SINGLE_EPS);
  }
}

/**
 * C API specific test - Transposed A (Complex Single Precision)
 * Fuzzes your core complex float pointer math against a large 100x100 random matrix.
 */
CTEST(cgeadd, c_api_matrix_n_100_m_100_transA) {
  CBLAS_ORDER order = CblasColMajor;

  blasint n = N;
  blasint m = M;

  blasint lda = n; 
  blasint ldc = m;

  float alpha[] = {2.0f, -1.0f};
  float beta[]  = {1.5f, 3.0f};

  float norm = check_cgeadd('C', order, CblasTrans, CblasNoTrans, m, n, alpha,
                             lda, beta, ldc);

  ASSERT_DBL_NEAR_TOL(0.0f, norm, SINGLE_EPS);
}
#endif

/* Check conjugation independently of the AXPBY-based reference helper. */
CTEST(cgeadd, conjugate_a) {
#ifndef NO_CBLAS
  const enum CBLAS_ORDER orders[] = {CblasColMajor, CblasRowMajor};
  const enum CBLAS_TRANSPOSE transa[] = {CblasConjNoTrans, CblasConjTrans};
  const enum CBLAS_TRANSPOSE transc[] = {CblasNoTrans, CblasTrans};
#endif
  const float alphas[4][2] = {{1.5, -0.5}, {1.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}};
  const float betas[4][2] = {{-0.5, 1.0}, {0.0, 0.0}, {0.5, -0.5}, {0.0, 0.0}};
  blasint m = 2, n = 3, lda = 5, ldc = 5;
  int api, order, ta, tc, coeff, i, j, k;

  for (api = 0; api < 3; api++) {
#ifdef NO_CBLAS
    if (api == 0) continue;
#endif
    for (order = 0; order < 2; order++) {
      if (api > 0 && order == 1) continue;
      for (ta = 0; ta < 2; ta++) {
        for (tc = 0; tc < 2; tc++) {
          for (coeff = 0; coeff < 4; coeff++) {
            float a[32], a_copy[32], c[32], expected[32];
            float alpha[2] = {alphas[coeff][0], alphas[coeff][1]};
            float beta[2] = {betas[coeff][0], betas[coeff][1]};

            for (k = 0; k < 32; k++) {
              a[k] = coeff >= 2 ? NAN : (float)(k + 1) * 0.25;
              c[k] = (float)(k - 3) * 0.5;
            }
            if (coeff == 1 || coeff == 3) {
              for (i = 0; i < m; i++) {
                for (j = 0; j < n; j++) {
                  int r = tc ? j : i, col = tc ? i : j;
                  int pos = 2 * (order ? r * ldc + col : r + col * ldc);
                  c[pos] = c[pos + 1] = NAN;
                }
              }
            }
            memcpy(a_copy, a, sizeof(a));
            memcpy(expected, c, sizeof(c));

            for (i = 0; i < m; i++) {
              for (j = 0; j < n; j++) {
                int ar = ta ? j : i, ac = ta ? i : j;
                int cr = tc ? j : i, cc = tc ? i : j;
                int apos = 2 * (order ? ar * lda + ac : ar + ac * lda);
                int cpos = 2 * (order ? cr * ldc + cc : cr + cc * ldc);
                float real = 0.0, imag = 0.0;
                if (coeff < 2) {
                  float xr = a[apos], xi = -a[apos + 1];
                  real = alpha[0] * xr - alpha[1] * xi;
                  imag = alpha[0] * xi + alpha[1] * xr;
                }
                if (coeff == 0 || coeff == 2) {
                  real += beta[0] * c[cpos] - beta[1] * c[cpos + 1];
                  imag += beta[0] * c[cpos + 1] + beta[1] * c[cpos];
                }
                expected[cpos] = real;
                expected[cpos + 1] = imag;
              }
            }

#ifndef NO_CBLAS
            if (api == 0) {
              cblas_cgeadd(orders[order], transa[ta], transc[tc],
                             m, n, alpha, a, lda, beta, c, ldc);
            } else
#endif
            {
              char transa_f = ta ? 'C' : 'R', transc_f = tc ? 'T' : 'N';
              if (api == 2) {
                transa_f = ta ? 'c' : 'r';
                transc_f = tc ? 't' : 'n';
              }
              BLASFUNC(cgeadd)(&m, &n, alpha, a, &lda, beta, c, &ldc,
                                  &transa_f, &transc_f);
            }

            ASSERT_EQUAL(0, memcmp(a_copy, a, sizeof(a)));
            for (k = 0; k < 32; k++) {
              ASSERT_TRUE(!isnan(c[k]) && !isinf(c[k]));
              ASSERT_DBL_NEAR_TOL(expected[k], c[k], SINGLE_EPS);
            }
          }
        }
      }
    }
  }
}

#endif
