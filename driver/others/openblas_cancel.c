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

#include "common.h"

/* Cooperative cancellation of in-flight operations.
 *
 * Every thread may designate a cancellation flag: a byte that the caller
 * owns and that becomes nonzero when the operations issued by that thread
 * are to be abandoned.  openblas_set_thread_cancel_flag() sets the
 * calling thread's flag (NULL: none, the default) and returns the previous
 * one, so that a nested designation can restore it.  Supported compute
 * drivers (currently the level-3 GEMM drivers) read the issuing
 * thread's flag pointer at operation entry and poll the flag at block
 * granularity; once it is nonzero the operation returns early, leaving
 * its output in an unspecified, partially-updated state. The library
 * itself stays consistent and can service further calls.
 *
 * OpenBLAS only ever reads the flag: setting it (from any thread) and
 * keeping it valid while it is designated are the caller's business, and
 * a flag that stays nonzero simply makes every later operation issued
 * under it return early.
 */

#if defined(_MSC_VER) && !defined(__clang__)
#define OPENBLAS_CANCEL_TLS __declspec(thread)
#elif defined(__clang__)
#if __has_feature(tls)
#define OPENBLAS_CANCEL_TLS __thread
#endif
#elif defined(__GNUC__) || defined(__SUNPRO_C) || defined(__xlC__)
#define OPENBLAS_CANCEL_TLS __thread
#endif

#ifdef OPENBLAS_CANCEL_TLS

static OPENBLAS_CANCEL_TLS const unsigned char *openblas_cancel_flag = NULL;

const unsigned char *openblas_set_thread_cancel_flag(const unsigned char *flag) {
  const unsigned char *old = openblas_cancel_flag;
  openblas_cancel_flag = flag;
  return old;
}

const unsigned char *openblas_get_thread_cancel_flag(void) {
  return openblas_cancel_flag;
}

#else

#include <pthread.h>

static pthread_key_t openblas_cancel_key;
static pthread_once_t openblas_cancel_key_once = PTHREAD_ONCE_INIT;
static int openblas_cancel_key_ok = 0;

static void openblas_cancel_key_init(void) {
  openblas_cancel_key_ok = (pthread_key_create(&openblas_cancel_key, NULL) == 0);
}

const unsigned char *openblas_get_thread_cancel_flag(void) {
  pthread_once(&openblas_cancel_key_once, openblas_cancel_key_init);
  if (!openblas_cancel_key_ok) return NULL;
  return (const unsigned char *)pthread_getspecific(openblas_cancel_key);
}

const unsigned char *openblas_set_thread_cancel_flag(const unsigned char *flag) {
  const unsigned char *old = openblas_get_thread_cancel_flag();
  if (openblas_cancel_key_ok)
    pthread_setspecific(openblas_cancel_key, (void *)flag);
  return old;
}

#endif
