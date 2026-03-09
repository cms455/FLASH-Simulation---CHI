!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonDetection/pem_closeDetectorFiles
!!
!! NAME
!!
!!  pem_closeDetectorFiles
!!
!! SYNOPSIS
!!
!!  call pem_closeDetectorFiles ()
!!
!! DESCRIPTION
!!
!!  Closes all detector files that are currently open. Only the master processor can close
!!  detector files.
!!
!! ARGUMENTS
!!
!!***

subroutine pem_closeDetectorFiles ()

  use ProtonEmission_data,  ONLY : pem_detectorFileUnits, &
                                   pem_globalMe,          &
                                   pem_numberOfDetectors

  implicit none

#include "constants.h"
#include "ProtonEmission.h"
#include "Flash.h"

  logical :: fileOpen

  integer :: detector
  integer :: fileUnit
!
!
!   ...Only the master processor is allowed to close detector files.
!
!
  if (pem_globalMe /= MASTER_PE) then
      return
  end if
!
!
!     ...Loop over all detectors, check their file status and close if open.
!
!
  do detector = 1,pem_numberOfDetectors

     fileUnit = pem_detectorFileUnits (detector)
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
end subroutine pem_closeDetectorFiles
