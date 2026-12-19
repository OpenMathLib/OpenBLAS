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
ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE
GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF
THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

**********************************************************************************/

/*
 * On Windows blas_memory_alloc commits a whole BUFFER_SIZE work area at once, so
 * the thread servers allocate a worker's work area when the worker first runs a
 * job, not when the library loads: allocating them at load time charges every
 * process that links OpenBLAS BUFFER_SIZE of commit per thread, whether or not it
 * ever calls BLAS (#5587).  This file is built into a binary of its own,
 * openblas_utest_startup, so that the check runs before any BLAS call.
 */

#include "openblas_utest.h"
#include <cblas.h>

#if defined(OS_WINDOWS) && !defined(OS_CYGWIN_NT)

static int committed_work_areas(void)
{
  MEMORY_BASIC_INFORMATION mbi;
  char *addr = NULL;
  int n = 0;

  while (VirtualQuery(addr, &mbi, sizeof(mbi)) == sizeof(mbi)) {
    if (mbi.State == MEM_COMMIT && mbi.Type == MEM_PRIVATE && mbi.RegionSize >= BUFFER_SIZE)
      n++;
    addr = (char *)mbi.BaseAddress + mbi.RegionSize;
  }

  return n;
}

CTEST(startup, no_thread_work_areas_committed)
{
  int threads;

#if defined(USE_OPENMP) && defined(USE_TLS)
  CTEST_LOG("skipped: with USE_TLS the OpenMP server allocates its buffers up front");
  return;
#endif

  ASSERT_EQUAL(0, committed_work_areas());

  /* resizing the pool must not allocate for threads that have not run a job either.
     These calls also keep the library in the link: without a reference to it, a static
     link drops memory.o and its constructor, and nothing loads the DLL, so the checks
     here would pass trivially in builds without BUILD_DOUBLE */
  threads = openblas_get_num_threads();
  openblas_set_num_threads(1);
  ASSERT_EQUAL(0, committed_work_areas());
  openblas_set_num_threads(threads);
  ASSERT_EQUAL(0, committed_work_areas());

#ifdef BUILD_DOUBLE
  {
    /* a level-3 call on at most two threads commits the caller's work area, which
       shows that the count sees these allocations, and at most one worker's: none
       for the threads that run no job */
    blasint n = 256;
    double alpha = 1.0, beta = 0.0;
    char trans = 'N';
    double *a = (double *)malloc(sizeof(double) * n * n);
    double *b = (double *)malloc(sizeof(double) * n * n);
    double *c = (double *)malloc(sizeof(double) * n * n);
    int i, areas;

    ASSERT_TRUE(a != NULL && b != NULL && c != NULL);
    for (i = 0; i < n * n; i++) {
      a[i] = 1.0;
      b[i] = 2.0;
    }

    openblas_set_num_threads(threads < 2 ? threads : 2);
    BLASFUNC(dgemm)(&trans, &trans, &n, &n, &n, &alpha, a, &n, b, &n, &beta, c, &n);
    openblas_set_num_threads(threads);
    ASSERT_DBL_NEAR_TOL(2.0 * n, c[0], 0.0);

    areas = committed_work_areas();
    ASSERT_TRUE(areas >= 1);
    ASSERT_TRUE(areas <= 2);

    free(a);
    free(b);
    free(c);
  }
#endif
}

#endif
