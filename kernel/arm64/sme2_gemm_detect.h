/***************************************************************************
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
derived from this software without specific prior written permission.
THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE OPENBLAS PROJECT OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE
GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF
THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*****************************************************************************/

/* Build and run-time checks for the SME2 kernels, also used to keep the SME1 direct sgemm out of their way. */
#ifndef SME2_GEMM_DETECT_H
#define SME2_GEMM_DETECT_H

/* The SME2 intrinsics used need Apple clang >= 17, LLVM clang >= 18 or GCC >= 14. Not with GCC on macOS:
   its libgcc lacks the SME support routines (__arm_tpidr2_save). */
#if defined(__ARM_FEATURE_SME) &&                                                                                \
    ((defined(__clang__) && ((defined(__apple_build_version__) && __clang_major__ >= 17) ||                      \
                             (!defined(__apple_build_version__) && __clang_major__ >= 18))) ||                   \
     (!defined(__clang__) && !defined(__APPLE__) && defined(__GNUC__) && __GNUC__ >= 14))
#define HAVE_SME2_GEMM 1

/* The kernels are built with the SME flags of their target (no SME2): the functions between
   S2_TARGET_PUSH and S2_TARGET_POP enable SME2 themselves. */
#if defined(__clang__)
#define S2_TARGET_PUSH _Pragma("clang attribute push(__attribute__((target(\"sme2\"))), apply_to = function)")
#define S2_TARGET_POP _Pragma("clang attribute pop")
#else
#define S2_TARGET_PUSH _Pragma("GCC push_options") _Pragma("GCC target(\"+sme2\")")
#define S2_TARGET_POP _Pragma("GCC pop_options")
#endif

#include <arm_sme.h>
#include "sme_fpsr.h"
#if defined(__APPLE__)
#include <sys/sysctl.h>
#elif defined(__linux__)
#include <sys/auxv.h>
#endif

/* SME2 with a 512-bit streaming vector length (the kernels assume 16 fp32 lanes).
   The vector length is read through inline asm: as a pure intrinsic svcntsw() can be
   speculated above the FEAT_SME2 test (clang if-converts the conjunction), and RDSVL
   is undefined on cores without FEAT_SME. */
/* Noinline, so that clang cannot if-convert the call above the FEAT_SME2 test. */
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
static int s2_sme2_svl_lanes(void) {
  uint64_t svl;
  __asm__ volatile("rdsvl %0, #1" : "=r"(svl)); /* streaming vector length in bytes */
  return (int)(svl / 4);
}

static inline int s2_usable(void) {
  static int ok = -1;
  if (ok < 0) {
    int sme2 = 0;
#if defined(__APPLE__)
    int v = 0;
    size_t len = sizeof(v);
    sme2 = sysctlbyname("hw.optional.arm.FEAT_SME2", &v, &len, NULL, 0) == 0 && v;
#ifdef DOUBLE
    /* The fp64 outer products need FEAT_SME_F64F64. Every Apple core with SME has it,
       so only an explicit zero counts as absent. */
    v = 0;
    len = sizeof(v);
    if (sysctlbyname("hw.optional.arm.FEAT_SME_F64F64", &v, &len, NULL, 0) == 0 && !v) sme2 = 0;
#endif
#elif defined(__linux__)
    sme2 = (getauxval(AT_HWCAP2) & (1UL << 37)) != 0; /* HWCAP2_SME2 */
#ifdef DOUBLE
    /* The fp64 outer products need FEAT_SME_F64F64. */
    if (!(getauxval(AT_HWCAP2) & (1UL << 25))) sme2 = 0; /* HWCAP2_SME_F64F64 */
#endif
#endif
    ok = sme2 && s2_sme2_svl_lanes() == 16;
  }
  return ok;
}

/* The kernel keeps M, N and K in int; larger problems (INTERFACE64) stay on the other kernels. */
#define S2_FITS(m, n, k) ((m) < (1L << 30) && (n) < (1L << 30) && (k) < (1L << 30))

#endif
#endif
