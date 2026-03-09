!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayDetection/xray_setupScreenXrays
!!
!! NAME
!!
!!  xray_setupScreenXrays
!!
!! SYNOPSIS
!!
!!  call xray_setupScreenXrays ()
!!
!! DESCRIPTION
!!
!!  Sets up the screen X-rays, which means to allocate the needed screen X-ray array.
!!  The screen X-rays are used to accumulate X-rays on the detector screen(s).
!!  The routine also sets up and commits a mpi type structure corresponding to the
!!  screen X-rays, which will be used when sending screen X-rays between processors.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine xray_setupScreenXrays ()

  use XrayImaging_data,  ONLY : xray_maxXrayCount,      &
                                xray_mpiScreenXrayType, &
                                xray_screenXrays
  
  use Driver_interface,  ONLY : Driver_abortFlash

#include "Flash_mpi_implicitNone.fh"

#include "XrayImaging.h"

  integer :: error
!
!
!     ...Allocate the screen X-ray array.
!
!
  allocate (xray_screenXrays (1:SCREEN_ATTRCOUNT,1:xray_maxXrayCount))
!
!
!     ...Create and commit the screen X-ray mpi type structure.
!
!
  call MPI_Type_Contiguous (SCREEN_ATTRCOUNT,                   &
                            FLASH_REAL,                         &
                                        xray_mpiScreenXrayType, &
                                        error                   )

  call MPI_Type_Commit (xray_mpiScreenXrayType, error)
!
!
!     ...Ready!
!
!
  return
end subroutine xray_setupScreenXrays
