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

#if defined(BUILD_COMPLEX16) && defined(__linux__)
#include <sys/mman.h>
#include <unistd.h>

/* A, x and y each end at an inaccessible page, so a read past the last element
 * of any of them faults. */
static void check_zhemv(char uplo)
{
    const size_t page = (size_t)sysconf(_SC_PAGESIZE);
    enum { N = 17 };
    const size_t size[3] = {2 * N * N * sizeof(double), 2 * N * sizeof(double),
                            2 * N * sizeof(double)};
    char *map[3], *end[3];
    double alpha[2] = {1, 0}, beta[2] = {0, 0}, *a, *x, *y;
    blasint n, inc = 1;
    int i, j, bad = 0;
    for (i = 0; i < 3; ++i) {
        size_t body = (size[i] + page - 1) / page * page;
        map[i] = (char *)mmap(NULL, body + page, PROT_READ | PROT_WRITE,
                              MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        ASSERT_TRUE(map[i] != (char *)MAP_FAILED);
        end[i] = map[i] + body;
        ASSERT_EQUAL(0, mprotect(end[i], page, PROT_NONE));
    }
    for (n = 1; n <= N; ++n) {
        a = (double *)end[0] - 2 * n * n;
        x = (double *)end[1] - 2 * n;
        y = (double *)end[2] - 2 * n;
        for (i = 0; i < n; ++i) {
            for (j = 0; j < n; ++j) {
                a[2 * (i + j * n)] = i * j % 5 - 2;
                a[2 * (i + j * n) + 1] = i - j;
            }
            x[2 * i] = i % 3 - 1;
            x[2 * i + 1] = i % 4 - 2;
            y[2 * i] = y[2 * i + 1] = 0;
        }
        BLASFUNC(zhemv)(&uplo, &n, alpha, a, &n, x, &inc, beta, y, &inc);
        for (i = 0; i < n; ++i) {
            double re = 0, im = 0;
            for (j = 0; j < n; ++j) {
                double ar = i * j % 5 - 2, ai = i - j;
                re += ar * x[2 * j] - ai * x[2 * j + 1];
                im += ar * x[2 * j + 1] + ai * x[2 * j];
            }
            bad += y[2 * i] != re || y[2 * i + 1] != im;
        }
    }
    for (i = 0; i < 3; ++i) {
        munmap(map[i], (size_t)(end[i] - map[i]) + page);
    }
    ASSERT_EQUAL(0, bad);
}

CTEST(hemv, zhemv_upper_reads_stay_in_bounds)
{
    check_zhemv('U');
}

CTEST(hemv, zhemv_lower_reads_stay_in_bounds)
{
    check_zhemv('L');
}
#endif
