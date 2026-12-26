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
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE
USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

**********************************************************************************/

/*
 * Threads of the application that call BLAS at the same time, each with an OpenMP thread
 * count of its own (#6372).  Every call then changes the thread count of the library while
 * the calls of the other threads are running.  Two things went wrong:
 *   - a call could be split into more jobs than its team has threads, and the jobs of a
 *     threaded level-3 driver that no thread picks up leave the others waiting forever;
 *   - the work area of a thread could be released while its job was still using it, and
 *     handed to a second job, which gives wrong results.
 * Both depend on timing, so without the fix this case fails in most runs, not in all.
 */

#include "openblas_utest.h"
#include <cblas.h>
#ifdef USE_OPENMP
#include <omp.h>
#if defined(_WIN32) && !defined(__CYGWIN__)
#include <windows.h>
#else
#include <pthread.h>
#endif
#endif

#if defined(USE_OPENMP) && defined(BUILD_DOUBLE)

#define OC_N 384
#define OC_ROUNDS 40
#define OC_CALLERS 4

struct oc_caller {
  int id;
  int team;
  /* rounds with a wrong result, or -1 if there was no memory */
  int bad;
};

/* Caller k uses a(i,l) = i + 1 + k and b(l,j) = j + 1 + k, so that c(i,j) =
   OC_N * (i + 1 + k) * (j + 1 + k): every partial sum is a small integer, and the result is
   exact however the product is split.  The entries differ between the callers, and between
   the rows and columns that the jobs of one call work on, so two jobs that use the same work
   area spoil each other's result. */
static void oc_run(struct oc_caller *caller)
{
  double *a = (double *)malloc(sizeof(double) * OC_N * OC_N);
  double *b = (double *)malloc(sizeof(double) * OC_N * OC_N);
  double *c = (double *)malloc(sizeof(double) * OC_N * OC_N);
  int k = caller -> id;
  int r, i, j, bad;

  if (a == NULL || b == NULL || c == NULL) {
    free(a);
    free(b);
    free(c);
    caller -> bad = -1;
    return;
  }

  for (j = 0; j < OC_N; j++) {
    for (i = 0; i < OC_N; i++) {
      a[i + j * OC_N] = i + 1 + k;
      b[i + j * OC_N] = j + 1 + k;
      c[i + j * OC_N] = -1.0;
    }
  }

  omp_set_num_threads(caller -> team);

  for (r = 0; r < OC_ROUNDS; r++) {
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, OC_N, OC_N, OC_N,
                1.0, a, OC_N, b, OC_N, 0.0, c, OC_N);

    bad = 0;
    for (j = 0; j < OC_N; j++) {
      for (i = 0; i < OC_N; i++) {
        if (c[i + j * OC_N] != (double)OC_N * (i + 1 + k) * (j + 1 + k))
          bad = 1;
        c[i + j * OC_N] = -1.0;
      }
    }
    caller -> bad += bad;
  }

  free(a);
  free(b);
  free(c);
}

#if defined(_WIN32) && !defined(__CYGWIN__)
static DWORD WINAPI oc_thread(LPVOID arg)
{
  oc_run((struct oc_caller *)arg);
  return 0;
}
#else
static void *oc_thread(void *arg)
{
  oc_run((struct oc_caller *)arg);
  return NULL;
}
#endif

CTEST(omp_callers, different_thread_counts)
{
  struct oc_caller caller[OC_CALLERS];
#if defined(_WIN32) && !defined(__CYGWIN__)
  HANDLE thread[OC_CALLERS];
#else
  pthread_t thread[OC_CALLERS];
#endif
  int tmax = omp_get_max_threads();
  int procs = openblas_get_num_procs();
  int k, started;

#ifdef USE_TLS
  CTEST_LOG("skipped: a USE_TLS build still frees thread buffers that are in use");
  return;
#endif

  /* no team larger than the machine, than the library allows, or than the test needs */
  if (tmax > procs) tmax = procs;
  if (tmax > MAX_CPU_NUMBER) tmax = MAX_CPU_NUMBER;
  if (tmax > 8) tmax = 8;
  if (tmax < 3) {
    CTEST_LOG("skipped: needs two different thread counts above one");
    return;
  }

  caller[0].team = tmax;
  caller[1].team = 2;
  caller[2].team = tmax - 1;
  caller[3].team = 3;

  started = 0;
  for (k = 0; k < OC_CALLERS; k++) {
    caller[k].id = k;
    caller[k].bad = 0;
#if defined(_WIN32) && !defined(__CYGWIN__)
    thread[k] = CreateThread(NULL, 0, oc_thread, &caller[k], 0, NULL);
    if (thread[k] == NULL) break;
#else
    if (pthread_create(&thread[k], NULL, oc_thread, &caller[k]) != 0) break;
#endif
    started++;
  }

  for (k = 0; k < started; k++) {
#if defined(_WIN32) && !defined(__CYGWIN__)
    WaitForSingleObject(thread[k], INFINITE);
    CloseHandle(thread[k]);
#else
    pthread_join(thread[k], NULL);
#endif
  }

  ASSERT_EQUAL(OC_CALLERS, started);
  for (k = 0; k < OC_CALLERS; k++) {
    if (caller[k].bad < 0)
      CTEST_ERR("caller %d: out of memory", k);
    if (caller[k].bad > 0)
      CTEST_ERR("caller %d (%d threads): %d of %d results are wrong", k, caller[k].team, caller[k].bad, OC_ROUNDS);
  }
}

#endif
