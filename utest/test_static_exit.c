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

/* Issue #6262: in a Windows program with OpenBLAS linked in statically, exit()
 * runs the library's destructor while the pool threads are still alive. It used
 * to call TerminateThread on a pool thread that was still busy after 50 ms, and
 * if that thread owned the heap lock, exit() hung on it (with 2 threads) or
 * crashed (with 4).
 *
 * The test starts itself again as a child, whose pool thread holds the heap
 * lock while the main thread calls exit(), and checks that the child ends.
 *
 * It needs exec_blas_async, i.e. a static libopenblas. */

#include "openblas_utest.h"
#include <cblas.h>

#if defined(_WIN32) && !defined(__CYGWIN__) && !defined(OS_WINDOWSSTORE) && defined(SMP_SERVER) && \
    !defined(USE_OPENMP) && (MAX_CPU_NUMBER >= 2)

#include <windows.h>
#include <stdio.h>
#include <stdlib.h>

#define CHILD_ENV        "OPENBLAS_UTEST_STATIC_EXIT_CHILD"
#define LOCK_HELD_MS     500     /* longer than the 50 ms blas_thread_shutdown waits */
#define CHILD_TIMEOUT_MS 20000

static HANDLE heap_locked;

static int hold_heap_lock(blas_arg_t *args, BLASLONG *range_m, BLASLONG *range_n,
                          void *sa, void *sb, BLASLONG pos)
{
  HeapLock(GetProcessHeap());
  SetEvent(heap_locked);
  Sleep(LOCK_HELD_MS);
  HeapUnlock(GetProcessHeap());
  return 0;
}

static void run_child(void)
{
  static blas_queue_t queue;

  openblas_set_num_threads(2);
  heap_locked = CreateEventA(NULL, TRUE, FALSE, NULL);

  blas_queue_init(&queue);
  queue.mode    = BLAS_DOUBLE | BLAS_REAL;
  queue.routine = (void *)hold_heap_lock;
  exec_blas_async(1, &queue);

  if (WaitForSingleObject(heap_locked, 10000) != WAIT_OBJECT_0)
    TerminateProcess(GetCurrentProcess(), 2);
  exit(0);
}

CTEST(static_exit, busy_pool_thread)
{
  char exe[MAX_PATH], cmd[MAX_PATH + 32];
  STARTUPINFOA si;
  PROCESS_INFORMATION pi;
  DWORD waited, code = 1;
  BOOL started;

  if (getenv(CHILD_ENV) != NULL) run_child();

  GetModuleFileNameA(NULL, exe, sizeof(exe));
  snprintf(cmd, sizeof(cmd), "\"%s\" static_exit", exe);
  ZeroMemory(&si, sizeof(si));
  si.cb = sizeof(si);

  SetEnvironmentVariableA(CHILD_ENV, "1");
  started = CreateProcessA(exe, cmd, NULL, NULL, FALSE, 0, NULL, NULL, &si, &pi);
  SetEnvironmentVariableA(CHILD_ENV, NULL);
  ASSERT_TRUE(started);

  waited = WaitForSingleObject(pi.hProcess, CHILD_TIMEOUT_MS);
  if (waited != WAIT_OBJECT_0) TerminateProcess(pi.hProcess, 3);
  GetExitCodeProcess(pi.hProcess, &code);
  CloseHandle(pi.hThread);
  CloseHandle(pi.hProcess);

  ASSERT_EQUAL(WAIT_OBJECT_0, waited);
  ASSERT_EQUAL(0, code);
}

#endif
