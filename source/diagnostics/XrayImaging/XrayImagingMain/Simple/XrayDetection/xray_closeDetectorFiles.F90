!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayDetection/xray_closeDetectorFiles
!!
!! NAME
!!
!!  xray_closeDetectorFiles
!!
!! SYNOPSIS
!!
!!  call xray_closeDetectorFiles ()
!!
!! DESCRIPTION
!!
!!  Closes all detector files that are currently open. Only the master processor can close
!!  detector files.
!!
!! ARGUMENTS
!!
!!***

subroutine xray_closeDetectorFiles ()

  use XrayImaging_data,  ONLY : xray_detectorFilesID,   &
                                xray_globalMe,          &
                                xray_numberOfDetectors

  implicit none

#include "constants.h"
#include "XrayImaging.h"
#include "Flash.h"

  logical :: fileOpen

  integer :: detector
  integer :: fileUnit
!
!
!   ...Only the master processor is allowed to close detector files.
!
!
  if (xray_globalMe /= MASTER_PE) then
      return
  end if
!
!
!     ...Loop over all detectors, check their file status and close if open.
!
!
  do detector = 1,xray_numberOfDetectors

     fileUnit = xray_detectorFilesID (detector)
     inquire (unit = fileUnit, opened = fileOpen)

     if (fileOpen) then
         close (fileUnit)
     end if

  end do
!
!
!    ...Ready!
!
!
  return
end subroutine xray_closeDetectorFiles
