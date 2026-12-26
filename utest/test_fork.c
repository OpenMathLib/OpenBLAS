/*****************************************************************************
Copyright (c) 2011-2014, The OpenBLAS Project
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

#include <sys/types.h>
#include <sys/wait.h>
#include <errno.h>
#include <pthread.h>
#include <signal.h>
#include <unistd.h>
#include <cblas.h>
#include "openblas_utest.h"

static void* xmalloc(size_t n)
{
    void* tmp;
    tmp = malloc(n);
    if (tmp == NULL) {
        fprintf(stderr, "Failed to allocate memory for the testcase.\n");
        exit(1);
    } else {
        return tmp;
    }
}

#ifdef BUILD_DOUBLE
static void check_dgemm(double *a, double *b, double *result, double *expected, blasint n)
{
    char trans1 = 'T';
    char trans2 = 'N';
    double zerod = 0, oned = 1;
    int i;
    BLASFUNC(dgemm)(&trans1, &trans2, &n, &n, &n, &oned, a, &n, b, &n, &zerod, result, &n);
    for(i = 0; i < n * n; ++i) {
        ASSERT_DBL_NEAR_TOL(expected[i], result[i], DOUBLE_EPS);
    }
}
#endif

CTEST(fork, safety)
{
#ifdef __UCLIBC__
#if !defined __UCLIBC_HAS_STUBS__ && !defined __ARCH_USE_MMU__
exit(0);
#endif
#endif
#ifndef BUILD_DOUBLE
exit(0);
#else
    blasint n = 1000;
    int i;

    double *a, *b, *c, *d;
    size_t n_bytes;

    pid_t fork_pid;
    pid_t fork_pid_nested;

    n_bytes = sizeof(*a) * n * n;

    a = xmalloc(n_bytes);
    b = xmalloc(n_bytes);
    c = xmalloc(n_bytes);
    d = xmalloc(n_bytes);

    // Put ones in a and b
    for(i = 0; i < n * n; ++i) {
        a[i] = 1;
        b[i] = 1;
    }

    // Compute a DGEMM product in the parent process prior to forking to
    // ensure that the OpenBLAS thread pool is initialized.
    char trans1 = 'T';
    char trans2 = 'N';
    double zerod = 0, oned = 1;
    BLASFUNC(dgemm)(&trans1, &trans2, &n, &n, &n, &oned, a, &n, b, &n, &zerod, c, &n);

    fork_pid = fork();
    if (fork_pid == -1) {
        perror("fork");
        CTEST_ERR("Failed to fork process.");
	    free(a);free(b);free(c);free(d);
    } else if (fork_pid == 0) {
        // Compute a DGEMM product in the child process to check that the
        // thread pool as been properly been reinitialized after the fork.
        check_dgemm(a, b, d, c, n);

        // Nested fork to check that the pthread_atfork protection can work
        // recursively
        fork_pid_nested = fork();
        if (fork_pid_nested == -1) {
            perror("fork");
            CTEST_ERR("Failed to fork nested process.");
	    free(a);free(b);free(c);free(d);
            exit(1);
        } else if (fork_pid_nested == 0) {
            check_dgemm(a, b, d, c, n);
	    free(a);free(b);free(c);free(d);
            exit(0);
        } else {
            check_dgemm(a, b, d, c, n);
            int child_status = 0;
            pid_t wait_pid = wait(&child_status);
	    free(a);free(b);free(c);free(d);
            ASSERT_EQUAL(wait_pid, fork_pid_nested);
            ASSERT_EQUAL(0, WEXITSTATUS (child_status));
            exit(0);
        }
    } else {
        check_dgemm(a, b, d, c, n);
        // Wait for the child to finish and check the exit code.
        int child_status = 0;
        pid_t wait_pid = wait(&child_status);
	    free(a);free(b);free(c);free(d);
        ASSERT_EQUAL(wait_pid, fork_pid);
        ASSERT_EQUAL(0, WEXITSTATUS (child_status));
    }
#endif
}

#ifdef BUILD_DOUBLE
static volatile int stop_calls;

static void *call_dgemm(void *arg)
{
    double **m = arg;
    char trans1 = 'T';
    char trans2 = 'N';
    double zerod = 0, oned = 1;
    blasint n = 200;

    while (!stop_calls)
        BLASFUNC(dgemm)(&trans1, &trans2, &n, &n, &n, &oned, m[0], &n, m[1], &n, &zerod, m[2], &n);
    return NULL;
}

static void *sleep_thread(void *arg)
{
    sleep(60);
    return arg;
}

static void *empty_thread(void *arg)
{
    return arg;
}

// Some versions of QEMU's user mode abort when a process with several threads
// forks and the child starts a thread. Try that without any BLAS call, in a
// child of its own so that nothing is left behind here.
static int can_start_thread_after_fork(void)
{
    int status = 1;
    pthread_t thread;
    pid_t pid = fork();

    if (pid == 0) {
        if (pthread_create(&thread, NULL, sleep_thread, NULL)) _exit(1);
        pid = fork();
        if (pid == 0)
            _exit(pthread_create(&thread, NULL, empty_thread, NULL) || pthread_join(thread, NULL));
        if (pid < 0 || waitpid(pid, &status, 0) != pid) _exit(1);
        _exit(status != 0);
    }
    return pid > 0 && waitpid(pid, &status, 0) == pid && status == 0;
}
#endif

// Fork while another thread is inside a threaded call. The parent used to hang
// in fork() and the child in its first call.
CTEST(fork, safety_while_another_thread_is_busy)
{
#ifdef __UCLIBC__
#if !defined __UCLIBC_HAS_STUBS__ && !defined __ARCH_USE_MMU__
exit(0);
#endif
#endif
#ifndef BUILD_DOUBLE
exit(0);
#else
    blasint n = 200;
    int i, child_status = 0;

    double *m[3], *d, *expected;
    size_t n_bytes = sizeof(double) * n * n;

    pthread_t thread;
    pid_t fork_pid, waited_pid;

    if (!can_start_thread_after_fork()) {
        CTEST_LOG("skipped, threads don't work after fork() here");
        return;
    }

    for(i = 0; i < 3; ++i) m[i] = xmalloc(n_bytes);
    d = xmalloc(n_bytes);
    expected = xmalloc(n_bytes);
    for(i = 0; i < n * n; ++i) {
        m[0][i] = 1;
        m[1][i] = 1;
        expected[i] = n;
    }

    stop_calls = 0;
    ASSERT_EQUAL(0, pthread_create(&thread, NULL, call_dgemm, m));

    for(i = 0; i < 10; ++i) {
        usleep(1000);
        alarm(60); // don't hang if this fails
        fork_pid = fork();
        if (fork_pid == 0) {
            alarm(30);
            check_dgemm(m[0], m[1], d, expected, n);
            exit(0);
        }
        waited_pid = waitpid(fork_pid, &child_status, 0);
        if (fork_pid < 0 || waited_pid != fork_pid || child_status != 0) break;
    }

    // A failed check leaves this function, so stop the other thread first
    stop_calls = 1;
    pthread_join(thread, NULL);
    ASSERT_TRUE(fork_pid > 0);
    ASSERT_EQUAL(fork_pid, waited_pid);
    ASSERT_TRUE(WIFEXITED(child_status));
    ASSERT_EQUAL(0, WEXITSTATUS(child_status));
    check_dgemm(m[0], m[1], d, expected, n);
    alarm(0);

    for(i = 0; i < 3; ++i) free(m[i]);
    free(d);
    free(expected);
#endif
}
