!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Detectors/thsc_setDetectorFileNames
!!
!! NAME
!!
!!  thsc_setDetectorFileNames
!!
!! SYNOPSIS
!!
!!  call thsc_setDetectorFileNames ()
!!
!! DESCRIPTION
!!
!!  Sets the detector file names for further use during a Thomson scattering event. The
!!  names of the detector files are as follows:
!!
!!              <basenm> ThscDetectorFile <detectorID>
!!
!!  where <basenm> is the simulation base name and <detectorID> contains the detector number.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!          
!!  1) As many detector file names are established as there were number of detectors
!!     specified. The detector number range is currently limited to 01-9999. If more
!!     detectors were specified, the routine aborts.
!!
!!  2) Although only the master processor will ever need these names, all processors
!!     get a copy of the detector names.
!!
!!***

subroutine thsc_setDetectorFileNames ()

  use Driver_interface,        ONLY : Driver_abortFlash

  use ThomsonScattering_data,  ONLY : thsc_baseName,          &
                                      thsc_detectorFilesName, &
                                      thsc_globalMe,          &
                                      thsc_numberOfDetectors

  implicit none

#include "constants.h"
#include "ThomsonScattering.h"
#include "Flash.h"

  character (len = 4                ) :: charDetectorNumber
  character (len = MAX_STRING_LENGTH) :: fileName

  integer :: detector
!
!
!   ...Abort, if number of detectors > 9999.
!
!
  if (thsc_numberOfDetectors > 9999) then
      call Driver_abortFlash ("thsc_setDetectorFileNames: number of detectors > 9999!")
  end if
!
!
!     ...Loop over all detectors and assemble the file name for each detector.
!
!
  allocate (thsc_detectorFilesName (1:thsc_numberOfDetectors))

  do detector = 1, thsc_numberOfDetectors

     write (charDetectorNumber,'(I4.4)') detector

     fileName = trim (thsc_baseName) // "ThscDetectorFile" // charDetectorNumber

     thsc_detectorFilesName (detector) = fileName

  end do
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_setDetectorFileNames
