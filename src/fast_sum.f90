!
! SPDX-FileCopyrightText: 2023 Transvalor S.A.
!
! SPDX-License-Identifier: MIT
!
! Override with -DFAST_MATH_CHUNK_P=<nonnegative integer>.
#ifndef FAST_MATH_CHUNK_P
#define FAST_MATH_CHUNK_P 6
#endif

module fast_sum
  !! Two fast & accurate sum are proposed for 1D arrays:
  !! By default, "fsum" will use the fsum_chunk approach. This method is at worst, one order of magnitud more accurate that "sum" and between 1.5 to 10 times faster
  !! A second approach is also proposed, "fsum_pair" which is the most accurate approach. cpu time can vary between x2 times slower or sometimes faster than intrinsic sum.
  use, intrinsic :: iso_fortran_env, only: sp=>real32, dp=>real64
  implicit none
  private

  public :: fsum, fsum_kahan
  integer, parameter :: chunk_p = FAST_MATH_CHUNK_P
  integer, parameter :: chunk64 = 2**chunk_p
  integer, parameter :: chunk32 = chunk64
  
  interface fsum
    !! Source: to the best of knowledge: Alves J. but heavily inspired by this paper https://epubs.siam.org/doi/10.1137/19M1257780
      module procedure fsum_chunk_1d_sp
      module procedure fsum_chunk_1d_sp_mask
      module procedure fsum_chunk_1d_dp
      module procedure fsum_chunk_1d_dp_mask
  end interface

  interface fsum_kahan
      module procedure fsum_kahan_1d_sp
      module procedure fsum_kahan_1d_sp_mask
      module procedure fsum_kahan_1d_dp
      module procedure fsum_kahan_1d_dp_mask
  end interface

  interface vneumaier
      module procedure vneumaier_sp
      module procedure vneumaier_dp
  end interface
  interface vneumaier_m
      module procedure vneumaier_m_sp
      module procedure vneumaier_m_dp
  end interface

  contains

  pure function fsum_chunk_1d_sp(a) result(sout)
      integer, parameter :: wp = sp
      integer, parameter :: chunk = chunk32
      integer, parameter :: iter_reduction = chunk_p
      real(wp), intent(in) :: a(:)
      real(wp) :: sout
      ! --
      real(wp) :: abatch(chunk)
      integer :: i, j, n, r, half, active
      ! -----------------------------
      n  = size(a)
      r = mod(n,chunk)
      
      abatch(1:r)       = a(1:r)
      abatch(r+1:chunk) = 0._wp
      do i = r+1, n-r, chunk
        !$omp simd
        do j = 0, chunk-1
            abatch(j+1) = abatch(j+1) + a(i+j)
        end do
      end do
      
      active = chunk
      do i = 1, iter_reduction
        half = active/2
        abatch(1:half) = abatch(1:half) + abatch(half+1:active)
        active = half
      end do
      sout = abatch(1)
  end function

  pure function fsum_chunk_1d_dp(a) result(sout)
      integer, parameter :: wp = dp
      integer, parameter :: chunk = chunk64
      integer, parameter :: iter_reduction = chunk_p
      real(wp), intent(in) :: a(:)
      real(wp) :: sout
      ! --
      real(wp) :: abatch(chunk)
      integer :: i, j, n, r, half, active
      ! -----------------------------
      n  = size(a)
      r = mod(n,chunk)
      
      abatch(1:r)       = a(1:r)
      abatch(r+1:chunk) = 0._wp
      do i = r+1, n-r, chunk
        !$omp simd
        do j = 0, chunk-1
            abatch(j+1) = abatch(j+1) + a(i+j)
        end do
      end do

      active = chunk
      do i = 1, iter_reduction
        half = active/2
        abatch(1:half) = abatch(1:half) + abatch(half+1:active)
        active = half
      end do
      sout = abatch(1)
  end function
  
  pure function fsum_chunk_1d_sp_mask(a,mask) result(sout)
      integer, parameter :: wp = sp
      integer, parameter :: chunk = chunk32
      integer, parameter :: iter_reduction = chunk_p
      real(wp), intent(in) :: a(:)
      logical, intent(in) :: mask(:)
      real(wp) :: sout
      ! --
      real(wp) :: abatch(chunk)
      integer :: i, j, n, r, half, active
      ! -----------------------------
      n  = size(a)
      r = mod(n,chunk)
      
      abatch(1:r)       = merge( a(1:r) , 0.0_wp , mask(1:r) )
      abatch(r+1:chunk) = 0._wp
      do i = r+1, n-r, chunk
        !$omp simd
        do j = 0, chunk-1
            abatch(j+1) = abatch(j+1) + merge( a(i+j) , 0.0_wp , mask(i+j) )
        end do
      end do
      
      active = chunk
      do i = 1, iter_reduction
        half = active/2
        abatch(1:half) = abatch(1:half) + abatch(half+1:active)
        active = half
      end do
      sout = abatch(1)
  end function

  pure function fsum_chunk_1d_dp_mask(a,mask) result(sout)
      integer, parameter :: wp = dp
      integer, parameter :: chunk = chunk64
      integer, parameter :: iter_reduction = chunk_p
      real(wp), intent(in) :: a(:)
      logical, intent(in) :: mask(:)
      real(wp) :: sout
      ! --
      real(wp) :: abatch(chunk)
      integer :: i, j, n, r, half, active
      ! -----------------------------
      n  = size(a)
      r = mod(n,chunk)
      
      abatch(1:r)       = merge( a(1:r) , 0.0_wp , mask(1:r) )
      abatch(r+1:chunk) = 0._wp
      do i = r+1, n-r, chunk
        !$omp simd
        do j = 0, chunk-1
            abatch(j+1) = abatch(j+1) + merge( a(i+j) , 0.0_wp , mask(i+j) )
        end do
      end do

      active = chunk
      do i = 1, iter_reduction
        half = active/2
        abatch(1:half) = abatch(1:half) + abatch(half+1:active)
        active = half
      end do
      sout = abatch(1)
  end function

  pure function fsum_kahan_1d_sp(a) result(sout)
      integer, parameter :: wp = sp
      integer, parameter :: chunk = chunk32
      integer, parameter :: iter_reduction = chunk_p
      real(wp), intent(in) :: a(:)
      real(wp) :: sout
      ! --
      real(wp) :: sbatch(chunk)
      real(wp) :: cbatch(chunk)
      integer :: i, j, n, r, half, active
      ! -----------------------------
      n  = size(a)
      r = mod(n,chunk)

      sbatch(1:r) = a(1:r)
      sbatch(r+1:chunk)  = 0.0_wp
      cbatch = 0.0_wp
      do i = r+1, n-r, chunk
        !$omp simd
        do j = 0, chunk-1
            call vneumaier( a(i+j) , sbatch(j+1) , cbatch(j+1) )
        end do
      end do  
      
      active = chunk
      do i = 1, iter_reduction
        half = active/2
        call vneumaier( sbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
        call vneumaier( cbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
        active = half
      end do
      sout = sbatch(1) + cbatch(1)
  end function

  pure function fsum_kahan_1d_dp(a) result(sout)
      integer, parameter :: wp = dp
      integer, parameter :: chunk = chunk64
      integer, parameter :: iter_reduction = chunk_p
      real(wp), intent(in) :: a(:)
      real(wp) :: sout
      ! --
      real(wp) :: sbatch(chunk)
      real(wp) :: cbatch(chunk)
      integer :: i, j, n, r, half, active
      ! -----------------------------
      n  = size(a)
      r = mod(n,chunk)

      sbatch(1:r) = a(1:r)
      sbatch(r+1:chunk)  = 0.0_wp
      cbatch = 0.0_wp
      do i = r+1, n-r, chunk
        !$omp simd
        do j = 0, chunk-1
            call vneumaier( a(i+j) , sbatch(j+1) , cbatch(j+1) )
        end do
      end do    
      
      active = chunk
      do i = 1, iter_reduction
        half = active/2
        call vneumaier( sbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
        call vneumaier( cbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
        active = half
      end do
      sout = sbatch(1) + cbatch(1)
  end function

  pure function fsum_kahan_1d_sp_mask(a,mask) result(sout)
      integer, parameter :: wp = sp
      integer, parameter :: chunk = chunk32
      integer, parameter :: iter_reduction = chunk_p
      real(wp), intent(in) :: a(:)
      logical, intent(in) :: mask(:)
      real(wp) :: sout
      ! --
      real(wp) :: sbatch(chunk)
      real(wp) :: cbatch(chunk)
      integer :: i, j, n, r, half, active
      ! -----------------------------
      n  = size(a)
      r = mod(n,chunk)

      sbatch(1:r) = merge( a(1:r) , 0.0_wp , mask(1:r) )
      sbatch(r+1:chunk)  = 0.0_wp
      cbatch = 0.0_wp
      do i = r+1, n-r, chunk
        !$omp simd
        do j = 0, chunk-1
            call vneumaier_m( a(i+j) , sbatch(j+1) , cbatch(j+1), mask(i+j) )
        end do
      end do 

      active = chunk
      do i = 1, iter_reduction
        half = active/2
        call vneumaier( sbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
        call vneumaier( cbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
        active = half
      end do
      sout = sbatch(1) + cbatch(1)
  end function

  pure function fsum_kahan_1d_dp_mask(a,mask) result(sout)
      integer, parameter :: wp = dp
      integer, parameter :: chunk = chunk64
      integer, parameter :: iter_reduction = chunk_p
      real(wp), intent(in) :: a(:)
      logical, intent(in) :: mask(:)
      real(wp) :: sout
      ! --
      real(wp) :: sbatch(chunk)
      real(wp) :: cbatch(chunk)
      integer :: i, j, n, r, half, active
      ! -----------------------------
      n  = size(a)
      r = mod(n,chunk)

      sbatch(1:r) = merge( a(1:r) , 0.0_wp , mask(1:r) )
      sbatch(r+1:chunk)  = 0.0_wp
      cbatch = 0.0_wp
      do i = r+1, n-r, chunk
        !$omp simd
        do j = 0, chunk-1
            call vneumaier_m( a(i+j) , sbatch(j+1) , cbatch(j+1), mask(i+j) )
        end do
      end do 

      active = chunk
      do i = 1, iter_reduction
        half = active/2
        call vneumaier( sbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
        call vneumaier( cbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
        active = half
      end do
      sout = sbatch(1) + cbatch(1)
  end function

  elemental subroutine vneumaier_sp(a,s,c)
  integer, parameter :: wp = sp
  include 'utilities/vneumaier.inc'
  end subroutine  

  elemental subroutine vneumaier_dp(a,s,c)
  integer, parameter :: wp = dp
  include 'utilities/vneumaier.inc'
  end subroutine  

  elemental subroutine vneumaier_m_sp(a,s,c,m)
  integer, parameter :: wp = sp
  include 'utilities/vneumaier_m.inc'
  end subroutine  

  elemental subroutine vneumaier_m_dp(a,s,c,m)
  integer, parameter :: wp = dp
  include 'utilities/vneumaier_m.inc'
  end subroutine  

end module fast_sum