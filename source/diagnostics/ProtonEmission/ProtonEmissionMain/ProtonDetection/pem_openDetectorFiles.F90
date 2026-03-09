!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonDetection/pem_openDetectorFiles
!!
!! NAME
!!
!!  pem_openDetectorFiles
!!
!! SYNOPSIS
!!
!!  call pem_openDetectorFiles ()
!!
!! DESCRIPTION
!!
!!  Opens the detector files for recording emission screen protons. This is done at
!!  initialization of a run, since the emission protons will be recorded on the same
!!  screen during the entire simulation. To each detector there corresponds one file,
!!  characterized by the detector number. Only the master processor opens the detector
!!  files. The names of the detector files is as follows:
!!
!!              <basenm> EmissionProtonDetector <detectorID>
!!
!!  where <basenm> is the simulation base name and <detectorID> contains the detector
!!  number.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!          
!!  The detector number range is currently limited to 01-99.
!!
!!***

subroutine pem_openDetectorFiles ()

  use Driver_interface,    ONLY : Driver_abortFlash

  use ProtonEmission_data, ONLY : pem_appendOldDetectorFiles, &
                                  pem_detectorFileNames,      &
                                  pem_detectorFileUnits,      &
                                  pem_detectorsAreSetup,      &
                                  pem_globalMe,               &
                                  pem_initDetectorFiles,      &
                                  pem_numberOfDetectors

  implicit none

#include "constants.h"
#include "ProtonEmission.h"
#include "Flash.h"

  character (len = MAX_STRING_LENGTH) :: fileName

  logical :: fileExists
  logical :: fileNew

  integer :: detector
  integer :: fileUnit
  integer :: ut_getFreeFileUnit
!
!
!   ...Open the files only on the master processor and only, if the detectors
!      were set up.
!
!
  if (pem_globalMe /= MASTER_PE) then
      return
  end if

  if (.not. pem_detectorsAreSetup) then
       call Driver_abortFlash ("pem_openDetectorFiles: The detectors have not been set up!")
  end if
!
!
!     ...Open all detectors.
!
!
  do detector = 1, pem_numberOfDetectors

     fileUnit = ut_getFreeFileUnit ()
     fileName = pem_detectorFileNames (detector)
     fileNew  = pem_initDetectorFiles

     if (pem_appendOldDetectorFiles) then
         inquire (file = fileName, exist = fileExists)
         fileNew = .not. fileExists
     end if

     if (fileNew) then
         open (fileUnit, file = fileName, status = 'REPLACE')
     else
         open (fileUnit, file = fileName, status = 'OLD', position = 'APPEND')
     end if

     pem_detectorFileUnits (detector) = fileUnit

  end do

  pem_initDetectorFiles = .false.
!
!
!    ...Ready!
!
!
  return
end subroutine pem_openDetectorFiles
