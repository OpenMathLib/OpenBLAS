/*****************************************************************************
Copyright (c) 2026, The OpenBLAS Project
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
ARE DISCLAIMED. IN NO EVENT SHALL THE OPENBLAS PROJECT OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF
THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

**********************************************************************************/

#include "openblas_utest.h"

#if defined(BUILD_SINGLE) && !defined(NO_CBLAS) && (defined(__linux__) || defined(__APPLE__))
#include <cblas.h>
#include <sys/mman.h>
#include <unistd.h>

/* A, B and C each end at an inaccessible page, so an access past the last element of any of them faults. Small
 * integers, so that the results are exact. */
static void check_ssymm(enum CBLAS_UPLO uplo)
{
    const size_t page = (size_t)sysconf(_SC_PAGESIZE);
    enum { M = 49, N = 3 };
    const size_t size[3] = {M * M * sizeof(float), M * N * sizeof(float), M * N * sizeof(float)};
    char *map[3], *end[3];
    blasint m;
    int i, j, k, bad = 0;
    for (i = 0; i < 3; ++i) {
        size_t body = (size[i] + page - 1) / page * page;
        map[i] = (char *)mmap(NULL, body + page, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0);
        ASSERT_TRUE(map[i] != (char *)MAP_FAILED);
        end[i] = map[i] + body;
        ASSERT_EQUAL(0, mprotect(end[i], page, PROT_NONE));
    }
    for (m = 1; m <= M; ++m) {
        float *a = (float *)end[0] - m * m, *b = (float *)end[1] - m * N, *c = (float *)end[2] - m * N;
        for (i = 0; i < m; ++i) {
            /* 99 in the triangle that must not be used */
            for (j = 0; j < m; ++j) a[i * m + j] = (uplo == CblasUpper ? j < i : j > i) ? 99 : (i + j) % 7 - 3;
            for (j = 0; j < N; ++j) b[i * N + j] = (i + 2 * j) % 5 - 2, c[i * N + j] = i - j;
        }
        cblas_ssymm(CblasRowMajor, CblasLeft, uplo, m, N, 2, a, m, b, N, 3, c, N);
        for (i = 0; i < m; ++i) {
            for (j = 0; j < N; ++j) {
                int sum = 0;
                for (k = 0; k < m; ++k) sum += ((i + k) % 7 - 3) * ((k + 2 * j) % 5 - 2);
                bad += c[i * N + j] != 2 * sum + 3 * (i - j);
            }
        }
    }
    for (i = 0; i < 3; ++i) munmap(map[i], (size_t)(end[i] - map[i]) + page);
    ASSERT_EQUAL(0, bad);
}

CTEST(ssymm, row_major_left_upper_stays_in_bounds)
{
    check_ssymm(CblasUpper);
}

CTEST(ssymm, row_major_left_lower_stays_in_bounds)
{
    check_ssymm(CblasLower);
}
#endif
