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

/* A change of streaming mode sets all cumulative exception flags in FPSR (Arm ARM, "FPSR, Floating-point Status Register").
   Callers that test the flags, as NumPy does, would see a division by zero, an overflow and an invalid operation that never
   happened. SME_KEEP_FPSR; in a block gives FPSR the value it had there when the block is left. */
#ifndef SME_FPSR_H
#define SME_FPSR_H

#include <stdint.h>

static inline uint64_t sme_fpsr_get(void) {
  uint64_t fpsr;
  __asm__ volatile("mrs %0, fpsr" : "=r"(fpsr));
  return fpsr;
}

static inline void sme_fpsr_put(const uint64_t *fpsr) { __asm__ volatile("msr fpsr, %0" : : "r"(*fpsr)); }

#define SME_KEEP_FPSR uint64_t sme_fpsr __attribute__((cleanup(sme_fpsr_put))) = sme_fpsr_get()

/* Built without SVE, a function that changes the streaming mode calls __arm_get_current_vg in its prologue, for the
   unwind information. On Linux, clang links with the libgcc of the system by default, and that has the routine only from
   GCC 16 on. So give each file with such functions its own copy, as a local symbol that does not replace the one of the
   runtime library for anybody else. As the ABI (AAPCS64) wants it without SVE, it returns the vector length in streaming
   mode and 0 otherwise, and changes no register but x0. */
#if defined(__clang__) && defined(__ELF__) && defined(__ARM_FEATURE_SME) && !defined(__ARM_FEATURE_SVE)
__asm__("	.ifndef __arm_get_current_vg\n"
        "	.pushsection .text, \"ax\", %progbits\n"
        "	.p2align 2\n"
        "	.type __arm_get_current_vg, %function\n"
        "__arm_get_current_vg:\n"
        "	.cfi_startproc\n"
        "	mrs x0, S3_3_C4_C2_2\n" /* SVCR */
        "	tbz x0, #0, 1f\n"       /* PSTATE.SM */
        "	.inst 0x04e0e3e0\n"     /* cntd x0 */
        "	ret\n"
        "1:	mov x0, xzr\n"
        "	ret\n"
        "	.cfi_endproc\n"
        "	.size __arm_get_current_vg, . - __arm_get_current_vg\n"
        "	.popsection\n"
        "	.endif\n");
#endif

#endif
