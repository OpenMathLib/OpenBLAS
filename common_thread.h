/*********************************************************************/
/* Copyright 2009, 2010 The University of Texas at Austin.           */
/* All rights reserved.                                              */
/*                                                                   */
/* Redistribution and use in source and binary forms, with or        */
/* without modification, are permitted provided that the following   */
/* conditions are met:                                               */
/*                                                                   */
/*   1. Redistributions of source code must retain the above         */
/*      copyright notice, this list of conditions and the following  */
/*      disclaimer.                                                  */
/*                                                                   */
/*   2. Redistributions in binary form must reproduce the above      */
/*      copyright notice, this list of conditions and the following  */
/*      disclaimer in the documentation and/or other materials       */
/*      provided with the distribution.                              */
/*                                                                   */
/*    THIS  SOFTWARE IS PROVIDED  BY THE  UNIVERSITY OF  TEXAS AT    */
/*    AUSTIN  ``AS IS''  AND ANY  EXPRESS OR  IMPLIED WARRANTIES,    */
/*    INCLUDING, BUT  NOT LIMITED  TO, THE IMPLIED  WARRANTIES OF    */
/*    MERCHANTABILITY  AND FITNESS FOR  A PARTICULAR  PURPOSE ARE    */
/*    DISCLAIMED.  IN  NO EVENT SHALL THE UNIVERSITY  OF TEXAS AT    */
/*    AUSTIN OR CONTRIBUTORS BE  LIABLE FOR ANY DIRECT, INDIRECT,    */
/*    INCIDENTAL,  SPECIAL, EXEMPLARY,  OR  CONSEQUENTIAL DAMAGES    */
/*    (INCLUDING, BUT  NOT LIMITED TO,  PROCUREMENT OF SUBSTITUTE    */
/*    GOODS  OR  SERVICES; LOSS  OF  USE,  DATA,  OR PROFITS;  OR    */
/*    BUSINESS INTERRUPTION) HOWEVER CAUSED  AND ON ANY THEORY OF    */
/*    LIABILITY, WHETHER  IN CONTRACT, STRICT  LIABILITY, OR TORT    */
/*    (INCLUDING NEGLIGENCE OR OTHERWISE)  ARISING IN ANY WAY OUT    */
/*    OF  THE  USE OF  THIS  SOFTWARE,  EVEN  IF ADVISED  OF  THE    */
/*    POSSIBILITY OF SUCH DAMAGE.                                    */
/*                                                                   */
/* The views and conclusions contained in the software and           */
/* documentation are those of the authors and should not be          */
/* interpreted as representing official policies, either expressed   */
/* or implied, of The University of Texas at Austin.                 */
/*********************************************************************/

#ifndef COMMON_THREAD
#define COMMON_THREAD

#ifdef USE_OPENMP
#include <omp.h>
extern void goto_set_num_threads(int nthreads);
#endif

/* Basic Thread Debugging */
#undef SMP_DEBUG

/* Thread Timing Debugging */
#undef TIMING_DEBUG

/* Global Parameter */
extern _Atomic int blas_cpu_number;
extern int blas_num_threads;
extern int blas_omp_linked;

#define BLAS_LEGACY	0x8000U
#define BLAS_PTHREAD	0x4000U
#define BLAS_NODE	0x2000U
#define BLAS_SHORT_SPIN	0x40000U

#define BLAS_PREC       0x000FU
#define BLAS_INT8       0x0000U
#define BLAS_BFLOAT16   0x0001U
#define BLAS_SINGLE     0x0002U
#define BLAS_DOUBLE     0x0003U
#define BLAS_XDOUBLE    0x0004U
#define BLAS_STOBF16    0x0008U
#define BLAS_DTOBF16    0x0009U
#define BLAS_BF16TOS    0x000AU
#define BLAS_BF16TOD    0x000BU

#define BLAS_REAL       0x0000U
#define BLAS_COMPLEX    0x1000U

#define BLAS_TRANSA	0x0030U	/* 2bit */
#define BLAS_TRANSA_N	0x0000U
#define BLAS_TRANSA_T	0x0010U
#define BLAS_TRANSA_R	0x0020U
#define BLAS_TRANSA_C	0x0030U
#define BLAS_TRANSA_SHIFT     4

#define BLAS_TRANSB	0x0300U	/* 2bit */
#define BLAS_TRANSB_N	0x0000U
#define BLAS_TRANSB_T	0x0100U
#define BLAS_TRANSB_R	0x0200U
#define BLAS_TRANSB_C	0x0300U
#define BLAS_TRANSB_SHIFT     8

#define BLAS_RSIDE      0x0400U
#define BLAS_RSIDE_SHIFT     10
#define BLAS_UPLO       0x0800U
#define BLAS_UPLO_SHIFT      11

#define BLAS_STATUS_NOTYET	0
#define BLAS_STATUS_QUEUED	1
#define BLAS_STATUS_RUNNING	2
#define BLAS_STATUS_FINISHED	4

typedef struct blas_queue {

  void *routine;
  BLASLONG position;
  BLASLONG assigned;

  blas_arg_t *args;
  void *range_m;
  void *range_n;

  /*
   * sa and sb are caller-owned inputs. worker_sb reports the sb workspace
   * used by the threading backend for the most recent invocation.
   * Keeping these roles separate prevents a reused queue from treating a
   * released workspace as input to its next invocation.
   */
  void *sa, *sb;
  void *worker_sb;

  struct blas_queue *next;

#if defined( __WIN32__) || defined(__CYGWIN32__) || defined(_WIN32) || defined(__CYGWIN__)
  /*
   * Link used exclusively by the Windows thread pool to chain the jobs that
   * are waiting to be picked up.  It is deliberately kept separate from
   * "next" above, which is owned (and rebuilt on every call) by whoever
   * submitted the job: appending to the pool must never write into the
   * queue nodes of another caller.
   */
  struct blas_queue *pool_next;
   CRITICAL_SECTION lock;
   HANDLE finish;
  volatile int finished;
#else
  pthread_mutex_t	 lock;
  pthread_cond_t	 finished;
#endif

  int mode, status;

#ifdef CONSISTENT_FPCSR
  unsigned int sse_mode, x87_mode;
#endif

#ifdef SMP_DEBUG
  int    num;
#endif
#ifdef TIMING_DEBUG
  unsigned int clocks;
#endif
} blas_queue_t;

#ifdef SMP_SERVER

extern int blas_server_avail;
extern int blas_omp_number_max;
int blas_omp_set_num_threads(int);
int openblas_omp_adaptive_env(void);
extern int blas_omp_threads_local;
extern int blas_is_num_threads_set_explicitly;

#if defined(_MSC_VER) && !defined(__clang__)
#define BLAS_THREAD_LOCAL __declspec(thread)
#elif defined(__clang__)
#if __has_feature(tls)
#define BLAS_THREAD_LOCAL __thread
#endif
#elif defined(__GNUC__) || defined(__SUNPRO_C) || defined(__xlC__)
#define BLAS_THREAD_LOCAL __thread
#elif defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L && !defined(__STDC_NO_THREADS__)
#define BLAS_THREAD_LOCAL _Thread_local
#endif

/* Non-zero while the current thread runs a job for the thread server: as a
   pool or OpenMP team thread, through the threads callback, or as the caller
   executing its own share in exec_blas().  num_cpu_avail() then returns 1, so
   that internally threaded kernels do not start nested parallel work. */
#ifdef BLAS_THREAD_LOCAL
extern BLAS_THREAD_LOCAL int blas_thread_in_job;
static __inline int blas_in_job(void) { return blas_thread_in_job; }
#else
int blas_in_job(void);
#endif

#if defined(ARCH_ARM64) && defined(OS_DARWIN) && defined(__clang__) && (defined(VORTEXM4) || defined(DYNAMIC_ARCH)) && \
    (!defined(BFLOAT16) || !defined(BGEMM)) && !defined(HFLOAT16)
#include <sys/sysctl.h>
#ifdef DYNAMIC_ARCH
extern char *gotoblas_corename(void);
#endif
/* Apple M4: level-3 BLAS and LAPACK run on one SME unit per P-cluster; measured on M4 Pro only, not on M5+. */
static __inline int sme_level3_threads(int nthreads) {
  static int units = 0;
#ifdef DYNAMIC_ARCH
  if (strcmp(gotoblas_corename(), "vortexm4") != 0) return nthreads;
#endif
  if (units == 0) {
    int cpus = 0, per = 0, u = 1;
    size_t len = sizeof(int);
    if (sysctlbyname("hw.perflevel0.physicalcpu", &cpus, &len, NULL, 0) == 0 &&
        (len = sizeof(int), sysctlbyname("hw.perflevel0.cpusperl2", &per, &len, NULL, 0) == 0) && per > 0 &&
        cpus / per > 1)
      u = cpus / per;
    units = u;
  }
  return nthreads < units ? nthreads : units;
}
#else
#define sme_level3_threads(nthreads) (nthreads)
#endif

#if defined(USE_OPENMP) && defined(ARCH_ARM64) && defined(OS_DARWIN) && (defined(VORTEXM4) || defined(DYNAMIC_ARCH))
#ifdef DYNAMIC_ARCH
extern char *gotoblas_corename(void);
#endif
/* Apple M4 with OpenMP: libomp parks idle threads on Apple Silicon (KMP_BLOCKTIME
   defaults to 0 there), and every threaded call wakes the rest of the OpenMP team,
   about 3 us per thread on average. A unit-stride level-1 call that reads and writes
   fewer than about 384 KB per thread that would be woken is faster on one thread;
   bytes is the memory the call reads and writes. Calls with other strides run a
   scalar loop and keep the team. Measured on M4 Pro only. */
static __inline int apple_omp_level1_threads(size_t bytes, int unit_stride, int nthreads) {
  if (nthreads <= 1 || !unit_stride) return nthreads;
#ifdef DYNAMIC_ARCH
  if (strcmp(gotoblas_corename(), "vortexm4") != 0) return nthreads;
#endif
  return bytes < (size_t)(nthreads - 1) * 384 * 1024 ? 1 : nthreads;
}
#else
#define apple_omp_level1_threads(bytes, unit_stride, nthreads) (nthreads)
#endif

static __inline int num_cpu_avail(int level) {

  if (blas_in_job()) return 1;

#ifdef USE_OPENMP
  /* If the user explicitly called openblas_set_num_threads(),
     respect that setting instead of overriding it with
     `omp_get_max_threads()` below (which is to get a default
     in case the user hasn't made an explicit choice). */
  if (blas_is_num_threads_set_explicitly) {
	  if (omp_in_parallel()) return 1;
    /* but no more threads than the team of this thread gets: the jobs of a level-3
       driver wait for each other, and those that no thread runs leave the others
       waiting forever. Not when the jobs run on something else: with OMP_ADAPTIVE the
       team is asked to have as many threads as there are jobs, and a threading callback
       brings its own */
    int explicit_nthreads = blas_cpu_number;
    if (explicit_nthreads > omp_get_max_threads()
        && !openblas_omp_adaptive_env() && !openblas_threads_callback_)
      explicit_nthreads = omp_get_max_threads();
    return level >= 3 ? sme_level3_threads(explicit_nthreads) : explicit_nthreads;
  }

int openmp_nthreads;
	openmp_nthreads=omp_get_max_threads();
	if (omp_in_parallel()) openmp_nthreads = blas_omp_threads_local;
#endif

#ifndef USE_OPENMP 
  if (blas_cpu_number == 1
#else
     if (openmp_nthreads == 1 
#endif
      ) return 1;        

#ifdef USE_OPENMP
     if (openmp_nthreads > blas_omp_number_max){
#ifdef DEBUG
     fprintf(stderr,"WARNING - more OpenMP threads requested (%d) than available (%d)\n",openmp_nthreads,blas_omp_number_max);
#endif
     openmp_nthreads = blas_omp_number_max;
     }
     if (blas_cpu_number != openmp_nthreads) {
	  openmp_nthreads = blas_omp_set_num_threads(openmp_nthreads);
  }
  /* not blas_cpu_number: a thread that calls at the same time can have set it to more
     threads than the team of this one has */
  return level >= 3 ? sme_level3_threads(openmp_nthreads) : openmp_nthreads;
#else

  return level >= 3 ? sme_level3_threads(blas_cpu_number) : blas_cpu_number;
#endif

}

static __inline void blas_queue_init(blas_queue_t *queue){

  queue -> sa    = NULL;
  queue -> sb    = NULL;
  queue -> worker_sb = NULL;
  queue-> next  = NULL;
}

int blas_thread_init(void);
int BLASFUNC(blas_thread_shutdown)(void);
void blas_thread_fork_prepare(void);
void blas_thread_fork_parent(void);
void blas_thread_fork_child(void);
int exec_blas(BLASLONG, blas_queue_t *);
int exec_blas_async(BLASLONG, blas_queue_t *);
int exec_blas_async_wait(BLASLONG, blas_queue_t *);

#else
int exec_blas_async(BLASLONG num_cpu, blas_param_t *param, pthread_t *);
int exec_blas_async_wait(BLASLONG num_cpu, pthread_t *blas_threads);
int exec_blas(BLASLONG num_cpu, blas_param_t *param, void *buffer);
#endif

#ifndef ASSEMBLER

void blas_level3_thread_enter(void);
void blas_level3_thread_leave(void);
void blas_level3_thread_fork_child(void);

int blas_level1_thread(int mode, BLASLONG m, BLASLONG n, BLASLONG k, void *alpha,
		       void *a, BLASLONG lda,
		       void *b, BLASLONG ldb,
		       void *c, BLASLONG ldc, int (*function)(void), int threads);

int gemm_thread_m (int mode, blas_arg_t *, BLASLONG *, BLASLONG *, int (*function)(blas_arg_t*, BLASLONG*, BLASLONG*,FLOAT *, FLOAT *, BLASLONG ), void *, void *, BLASLONG);

int gemm_thread_n (int mode, blas_arg_t *, BLASLONG *, BLASLONG *, int (*function)(blas_arg_t*, BLASLONG*, BLASLONG*,FLOAT*, FLOAT*, BLASLONG), void *, void *, BLASLONG);

int gemm_thread_mn(int mode, blas_arg_t *, BLASLONG *, BLASLONG *, int (*function)(blas_arg_t*, BLASLONG*, BLASLONG*,FLOAT *, FLOAT *, BLASLONG), void *, void *, BLASLONG);

int gemm_thread_variable(int mode, blas_arg_t *, BLASLONG *, BLASLONG *, int (*function)(blas_arg_t*, BLASLONG*, BLASLONG*,FLOAT *, FLOAT *, BLASLONG), void *, void *, BLASLONG, BLASLONG);

int trsm_thread(int mode, BLASLONG m, BLASLONG n,
		double alpha_r, double alpha_i,
		void *a, BLASLONG lda,
		void *c, BLASLONG ldc, int (*function)(void), void *buffer);

int syrk_thread(int mode, blas_arg_t *, BLASLONG *, BLASLONG *, int (*function)(blas_arg_t*, BLASLONG*, BLASLONG*, FLOAT *, FLOAT *, BLASLONG), void*, void*, BLASLONG);

int getrf_thread(int mode, BLASLONG m, BLASLONG n, BLASLONG k,
		 void *offsetA, BLASLONG lda,
		 void *offsetB, BLASLONG jb,
		 void *ipiv, BLASLONG offset, int (*function)(void), void *buffer);

#endif  /* ENDIF ASSEMBLER */

#endif
