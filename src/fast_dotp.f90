!
! SPDX-FileCopyrightText: 2023 Transvalor S.A.
!
! SPDX-License-Identifier: MIT
!
! Override with -DFAST_MATH_CHUNK_P=<nonnegative integer>.
#ifndef FAST_MATH_CHUNK_P
#define FAST_MATH_CHUNK_P 6
#endif

module fast_dotp
    !! A faster and more accurate implementation of the dot_product intrinsic. 
    !! It uses the same principle as fsum_chunk but considering local multiplications that can be vectorized for faster summation.
    use, intrinsic :: iso_fortran_env, only: sp=>real32, dp=>real64
    implicit none
    private
    
    public :: fprod, fprod_kahan
    integer, parameter :: chunk_p = FAST_MATH_CHUNK_P
    integer, parameter :: chunk64 = 2**chunk_p
    integer, parameter :: chunk32 = chunk64
    
    interface fprod
        module procedure fprod_sp
        module procedure fprod_sp_weighted
        module procedure fprod_dp
        module procedure fprod_dp_weighted
    end interface

    interface fprod_kahan
        module procedure fprod_kahan_sp
        module procedure fprod_kahan_sp_weighted
        module procedure fprod_kahan_dp
        module procedure fprod_kahan_dp_weighted
    end interface

    interface vneumaier
      module procedure vneumaier_sp
      module procedure vneumaier_dp
    end interface
    
    contains

    pure function fprod_sp(a,b) result(p)
        integer, parameter :: wp = sp
        integer, parameter :: chunk = chunk32
        integer, parameter :: iter_reduction = chunk_p
        real(wp), intent(in) :: a(:)
        real(wp), intent(in) :: b(:)
        real(wp) :: p
        ! --
        real(wp) :: abatch(chunk)
        integer :: i, j, n, r, half, active
        ! -----------------------------
        n = size(a)
        r = mod(n,chunk)

        abatch(1:r)       = a(1:r)*b(1:r)
        abatch(r+1:chunk) = 0._wp
        do i = r+1, n-r, chunk
          !$omp simd
          do j = 0, chunk-1
              abatch(j+1) = abatch(j+1) + a(i+j)*b(i+j)
          end do
        end do
        
        active = chunk
        do i = 1, iter_reduction
          half = active/2
          abatch(1:half) = abatch(1:half) + abatch(half+1:active)
          active = half
        end do
        p = abatch(1)
    end function
  
    pure function fprod_dp(a,b) result(p)
        integer, parameter :: wp = dp
        integer, parameter :: chunk = chunk64
        integer, parameter :: iter_reduction = chunk_p
        real(wp), intent(in) :: a(:)
        real(wp), intent(in) :: b(:)
        real(wp) :: p
        ! --
        real(wp) :: abatch(chunk)
        integer :: i, j, n, r, half, active
        ! -----------------------------
        n = size(a)
        r = mod(n,chunk)

        abatch(1:r)       = a(1:r)*b(1:r)
        abatch(r+1:chunk) = 0._wp
        do i = r+1, n-r, chunk
          !$omp simd
          do j = 0, chunk-1
              abatch(j+1) = abatch(j+1) + a(i+j)*b(i+j)
          end do
        end do
        
        active = chunk
        do i = 1, iter_reduction
          half = active/2
          abatch(1:half) = abatch(1:half) + abatch(half+1:active)
          active = half
        end do
        p = abatch(1)
    end function
    
    pure function fprod_sp_weighted(a,b,w) result(p)
        integer, parameter :: wp = sp
        integer, parameter :: chunk = chunk32
        integer, parameter :: iter_reduction = chunk_p
        real(wp), intent(in) :: a(:)
        real(wp), intent(in) :: b(:)
        real(wp), intent(in) :: w(:)
        real(wp) :: p
        ! --
        real(wp) :: abatch(chunk)
        integer :: i, j, n, r, half, active
        ! -----------------------------
        n = size(a)
        r = mod(n,chunk)

        abatch(1:r)       = a(1:r)*b(1:r)*w(1:r)
        abatch(r+1:chunk) = 0._wp
        do i = r+1, n-r, chunk
          !$omp simd
          do j = 0, chunk-1
              abatch(j+1) = abatch(j+1) + a(i+j)*b(i+j)*w(i+j)
          end do
        end do
        
        active = chunk
        do i = 1, iter_reduction
          half = active/2
          abatch(1:half) = abatch(1:half) + abatch(half+1:active)
          active = half
        end do
        p = abatch(1)
    end function
  
    pure function fprod_dp_weighted(a,b,w) result(p)
        integer, parameter :: wp = dp
        integer, parameter :: chunk = chunk64
        integer, parameter :: iter_reduction = chunk_p
        real(wp), intent(in) :: a(:)
        real(wp), intent(in) :: b(:)
        real(wp), intent(in) :: w(:)
        real(wp) :: p
        ! --
        real(wp) :: abatch(chunk)
        integer :: i, j, n, r, half, active
        ! -----------------------------
        n = size(a)
        r = mod(n,chunk)

        abatch(1:r)       = a(1:r)*b(1:r)*w(1:r)
        abatch(r+1:chunk) = 0._wp
        do i = r+1, n-r, chunk
          !$omp simd
          do j = 0, chunk-1
              abatch(j+1) = abatch(j+1) + a(i+j)*b(i+j)*w(i+j)
          end do
        end do
        
        active = chunk
        do i = 1, iter_reduction
          half = active/2
          abatch(1:half) = abatch(1:half) + abatch(half+1:active)
          active = half
        end do
        p = abatch(1)
    end function

    pure function fprod_kahan_sp(a,b) result(p)
        integer, parameter :: wp = sp
        integer, parameter :: chunk = chunk32
        integer, parameter :: iter_reduction = chunk_p
        real(wp), intent(in) :: a(:)
        real(wp), intent(in) :: b(:)
        real(wp) :: p
        ! --
        real(wp) :: sbatch(chunk)
        real(wp) :: cbatch(chunk)
        integer :: i, j, n, r, half, active
        ! -----------------------------
        n = size(a)
        r = mod(n,chunk)
        
        sbatch(1:r) = a(1:r) * b(1:r)
        sbatch(r+1:chunk)  = 0.0_wp
        cbatch = 0.0_wp 
        do i = r+1, n-r, chunk
          !$omp simd
          do j = 0, chunk-1
              call vneumaier( a(i+j)*b(i+j) , sbatch(j+1) , cbatch(j+1) )
          end do
        end do
        
        active = chunk
        do i = 1, iter_reduction
          half = active/2
          call vneumaier( sbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
          call vneumaier( cbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
          active = half
        end do
        p = sbatch(1) + cbatch(1)
    end function

    pure function fprod_kahan_dp(a,b) result(p)
        integer, parameter :: wp = dp
        integer, parameter :: chunk = chunk64
        integer, parameter :: iter_reduction = chunk_p
        real(wp), intent(in) :: a(:)
        real(wp), intent(in) :: b(:)
        real(wp) :: p
        ! --
        real(wp) :: sbatch(chunk)
        real(wp) :: cbatch(chunk)
        integer :: i, j, n, r, half, active
        ! -----------------------------
        n = size(a)
        r = mod(n,chunk)
        
        sbatch(1:r) = a(1:r) * b(1:r)
        sbatch(r+1:chunk)  = 0.0_wp
        cbatch = 0.0_wp 
        do i = r+1, n-r, chunk
          !$omp simd
          do j = 0, chunk-1
              call vneumaier( a(i+j)*b(i+j) , sbatch(j+1) , cbatch(j+1) )
          end do
        end do
        
        active = chunk
        do i = 1, iter_reduction
          half = active/2
          call vneumaier( sbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
          call vneumaier( cbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
          active = half
        end do
        p = sbatch(1) + cbatch(1)
    end function

    pure function fprod_kahan_sp_weighted(a,b,w) result(p)
        integer, parameter :: wp = sp
        integer, parameter :: chunk = chunk32
        integer, parameter :: iter_reduction = chunk_p
        real(wp), intent(in) :: a(:)
        real(wp), intent(in) :: b(:)
        real(wp), intent(in) :: w(:)
        real(wp) :: p
        ! --
        real(wp) :: sbatch(chunk)
        real(wp) :: cbatch(chunk)
        integer :: i, j, n, r, half, active
        ! -----------------------------
        n = size(a)
        r = mod(n,chunk)
        
        sbatch(1:r) = a(1:r) * b(1:r) * w(1:r)
        sbatch(r+1:chunk)  = 0.0_wp
        cbatch = 0.0_wp
        do i = r+1, n-r, chunk
          !$omp simd
          do j = 0, chunk-1
              call vneumaier( a(i+j)*b(i+j)*w(i+j) , sbatch(j+1) , cbatch(j+1) )
          end do
        end do
        
        active = chunk
        do i = 1, iter_reduction
          half = active/2
          call vneumaier( sbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
          call vneumaier( cbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
          active = half
        end do
        p = sbatch(1) + cbatch(1)
    end function

    pure function fprod_kahan_dp_weighted(a,b,w) result(p)
        integer, parameter :: wp = dp
        integer, parameter :: chunk = chunk64
        integer, parameter :: iter_reduction = chunk_p
        real(wp), intent(in) :: a(:)
        real(wp), intent(in) :: b(:)
        real(wp), intent(in) :: w(:)
        real(wp) :: p
        ! --
        real(wp) :: sbatch(chunk)
        real(wp) :: cbatch(chunk)
        integer :: i, j, n, r, half, active
        ! -----------------------------
        n = size(a)
        r = mod(n,chunk)
        
        sbatch(1:r) = a(1:r) * b(1:r) * w(1:r)
        sbatch(r+1:chunk)  = 0.0_wp
        cbatch = 0.0_wp 
        do i = r+1, n-r, chunk
          !$omp simd
          do j = 0, chunk-1
              call vneumaier( a(i+j)*b(i+j)*w(i+j) , sbatch(j+1) , cbatch(j+1) )
          end do
        end do
        
        active = chunk
        do i = 1, iter_reduction
          half = active/2
          call vneumaier( sbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
          call vneumaier( cbatch(half+1:active) , sbatch(1:half) , cbatch(1:half) )
          active = half
        end do
        p = sbatch(1) + cbatch(1)
    end function

    elemental subroutine vneumaier_sp(a,s,c)
    integer, parameter :: wp = sp
    include 'utilities/vneumaier.inc'
    end subroutine  

    elemental subroutine vneumaier_dp(a,s,c)
    integer, parameter :: wp = dp
    include 'utilities/vneumaier.inc'
    end subroutine  

  end module fast_dotp