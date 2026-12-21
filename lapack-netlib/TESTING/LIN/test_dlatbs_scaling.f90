! SPDX-FileCopyrightText: The LAPACK Authors
! SPDX-License-Identifier: BSD-3-Clause
!
! Check the maximum used by the non-transposed DLATBS overflow tests.
program test_dlatbs_scaling
  use, intrinsic :: iso_fortran_env, only: dp => real64
  implicit none
  real(dp) :: ab(2,4), x(4), cnorm(4), scale, small, big
  real(dp), external :: dlamch
  external :: dlatbs
  integer :: info

  small = dlamch('Safe minimum') / dlamch('Precision')
  big = 1.0_dp / small
  ab = 0
  ab(2,:) = 1
  ab(1,3) = 0.5_dp

  ! A large solved entry must not keep forcing later columns to scale.
  x = [0.0_dp, 0.0_dp, 4.0_dp, big]
  call dlatbs('U', 'N', 'N', 'N', 4, 1, ab, 2, x, scale, cnorm, info)
  if (info /= 0 .or. scale /= 1 .or. x(2) /= -2) error stop 1

  ! Conversely, the update of x(3) creates a new maximum inside the
  ! band. The next column needs to scale even though the RHS was small.
  ab(2,4) = small
  ab(1,4) = 0.75_dp
  x = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]
  call dlatbs('U', 'N', 'N', 'N', 4, 1, ab, 2, x, scale, cnorm, info)
  if (info /= 0 .or. .not. (scale > 0 .and. scale < 1)) error stop 2
  if (abs(x(2) - 0.375_dp * (scale * big)) > epsilon(scale)) error stop 3
end program test_dlatbs_scaling
