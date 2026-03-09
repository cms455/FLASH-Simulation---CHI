!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LightDetection/thsc_closeDetectorFiles
!!
!! NAME
!!
!!  thsc_closeDetectorFiles
!!
!! SYNOPSIS
!!
!!  call thsc_closeDetectorFiles ()
!!
!! DESCRIPTION
!!
!!  Closes all detector files that are currently open. Only the master processor can close
!!  detector files.
!!
!! ARGUMENTS
!!  none
!!***

subroutine thsc_closeDetectorFiles ()

  use ThomsonScattering_data,ONLY : thsc_detectorFilesID,   &
                                  thsc_spectrumFilesID,   &
                                  thsc_globalMe,          &
                                  thsc_numberOfDetectors

  implicit none

#include "constants.h"
#include "ThomsonScattering.h"
#include "Flash.h"

  logical :: fileOpen

  integer :: detector
  integer :: fileUnit
!
!
!   ...Only the master processor is allowed to close detector files.
!
!
  if (thsc_globalMe /= MASTER_PE) then
      return
  end if
!
!
!     ...Loop over all detectors, check their file status and close if open.
!
!
  do detector = 1,thsc_numberOfDetectors

     fileUnit = thsc_detectorFilesID (detector)
     inquire (unit = fileUnit, opened = fileOpen)

     if (fileOpen) then
         close (fileUnit)
     end if

     fileUnit = thsc_spectrumFilesID (detector)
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
end subroutine thsc_closeDetectorFiles
