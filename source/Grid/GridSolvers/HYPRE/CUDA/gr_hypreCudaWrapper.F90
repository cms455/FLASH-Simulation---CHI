!! Updated from hypre example cudaf.f
!! Baowei Liu<baowei.liu@rochester.end>, 12.14.2022
!!
!     Copyright (c) 1998 Lawrence Livermore National Security, LLC and other
!     HYPRE Project Developers. See the top-level COPYRIGHT file for details.
!
!     SPDX-License-Identifier: (Apache-2.0 OR MIT)

! This file contains the module defining Fortran interfaces for the CUDA Runtime API
! Copied and modified from:
!    https://raw.githubusercontent.com/starkiller-astro/XNet/master/source/cudaf.f90


Module gr_hypreCudaWrapper
  ! Interface to CUDA Runtime API

  use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_size_t

  implicit none

  integer(c_int), parameter :: cudaMemAttachGlobal = 1
  integer(c_int), parameter :: cudaMemAttachHost = 2
  integer(c_int), parameter :: cudaMemAttachSingle = 4

  !include "cudaDeviceProp.fh"
  interface
!  interface cudaMallocManaged 

    integer(c_int) function cudaMallocManaged(dPtr, size, flags) bind(c, name="cudaMallocManaged")
        use, intrinsic :: iso_c_binding
        type(c_ptr), intent(out) :: dPtr
        integer(c_size_t), value :: size
        integer(c_int), value :: flags
     end function cudaMallocManaged
!  end interface

!  interface cudaFree 
     integer(c_int) function cudaFree(dPtr) bind(c, name="cudaFree")
        use, intrinsic :: iso_c_binding
        type(c_ptr), value :: dPtr
     end function cudaFree

  end interface

  contains

  ! wrapper functions

  integer function device_malloc_managed(nbytes, dPtr) result(stat)
     use, intrinsic :: iso_c_binding, only: c_size_t, c_ptr
     use, intrinsic :: iso_fortran_env, only: int64
     integer(int64), intent(in) :: nbytes
     type(c_ptr), intent(inout) :: dPtr
     stat = cudaMallocManaged(dPtr, int(nbytes,c_size_t), cudaMemAttachGlobal)
  end function device_malloc_managed
         !
  integer function device_free(dPtr) result(stat)
    use, intrinsic :: iso_c_binding, only: c_ptr
    type(c_ptr), intent(inout) :: dPtr
    stat = cudaFree(dPtr)
  end function device_free

end module gr_hypreCudaWrapper
