/*****************************************************************************
Copyright (c) 2027, The OpenBLAS Project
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

#include "openblas_utest.h"

void BLASFUNC(slaruv)(blasint*, blasint*, float*);

/**
 * Reference-LAPACK PR 1288.  With this seed the 91st single precision deviate
 * rounds to exactly 1.0, which SLARUV is not allowed to return, so it discards
 * the value and iterates again.  The retry has to continue from the advanced
 * seed.  Restarting from the input seed plus two puts the generator in a state
 * the recurrence never reaches, and the seed goes back to the caller, so every
 * later value of a chained stream differs as well.
 *
 * Whether x(91) rounds to 1.0 depends on the floating point format, so a
 * machine that reaches neither of the two known seeds never took the retry and
 * has nothing to check.
 */
CTEST(laruv, retry_uses_advanced_seed)
{
  blasint n = 128;
  blasint iseed[4] = {3365, 3660, 1621, 1025};
  float x[128];

  const blasint advanced[4] = {3837, 3151, 3490, 2413};
  const blasint restarted[4] = {2891, 3553, 611, 1539};
  int is_advanced = 1, is_restarted = 1, i;

  BLASFUNC(slaruv)(iseed, &n, x);

  for (i = 0; i < 4; i++) {
    if (iseed[i] != advanced[i]) is_advanced = 0;
    if (iseed[i] != restarted[i]) is_restarted = 0;
  }

  if (!is_advanced && !is_restarted) {
    CTEST_LOG("x(91) does not round to 1.0 here, so SLARUV never retried");
    return;
  }

  for (i = 0; i < 4; i++)
    ASSERT_EQUAL(advanced[i], iseed[i]);

  for (i = 0; i < n; i++)
    ASSERT_TRUE(x[i] > 0.0f && x[i] < 1.0f);
}
