!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayDetection/xray_openDetectorFiles
!!
!! NAME
!!
!!  xray_openDetectorFiles
!!
!! SYNOPSIS
!!
!!  call xray_openDetectorFiles (real, intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Opens the detector files for recording screen X-rays for active X-ray detectors only.
!!  To each detector there corresponds one file, characterized by the detector number and
!!  the current simulation time. Only the master processor opens the detector files. The
!!  names of the detector files is as follows:
!!
!!              <basenm> XrayDetectorFile <detectorID> _ <timeSimulation>
!!
!!  where <basenm> is the simulation base name, <detectorID> contains the detector number
!!  and <timeSimulation> is the current simulation time.
!!
!! ARGUMENTS
!!
!!  timeSimulation  : current simulation time
!!
!! NOTES
!!          
!!  1) Only detector files are opened for active detectors. The detector number range is
!!     currently limited to 01-99. If this routine is called, then there is at least one
!!     active X-ray detector.
!!
!!  2) A runtime parameter exists which enables suppression of the _<timeSimulation> part
!!     of the detector file names.
!!
!!***

subroutine xray_openDetectorFiles (timeSimulation)

  use Driver_interface,  ONLY : Driver_abortFlash

  use XrayImaging_data,  ONLY : xray_baseName,                  &
                                xray_detectors,                 &
                                xray_detectorFileNameTimeStamp, &
                                xray_detectorFilesID,           &
                                xray_globalMe,                  &
                                xray_numberOfDetectors

  implicit none

#include "constants.h"
#include "XrayImaging.h"
#include "Flash.h"

  real, intent (in) :: timeSimulation

  character (len = 2                ) :: charDetectorID
  character (len = 20               ) :: charTime
  character (len = MAX_STRING_LENGTH) :: fileName

  logical :: detectorActive

  integer :: detector
  integer :: fileUnit
  integer :: unprocessedXrays
  integer :: ut_getFreeFileUnit

  real    :: time2record
!
!
!   ...Open the files only on the master processor.
!
!
  if (xray_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Prepare the time label (just in case).
!
!
  write (charTime,'(es20.3)') timeSimulation
  charTime = adjustl (charTime)  ! remove empty characters on left
!
!
!     ...Loop over all detectors, assemble the file name for each active detector and
!        open the file.
!
!
  do detector = 1, xray_numberOfDetectors

     time2record      = xray_detectors (detector) % time2record
     unprocessedXrays = xray_detectors (detector) % unprocessedXrays

     detectorActive = (time2record <= timeSimulation) .and. (unprocessedXrays > 0)

     if (detectorActive) then

         write (charDetectorID,'(I2.2)') detector

         fileUnit = ut_getFreeFileUnit ()

         fileName = trim (xray_baseName)   // &
                    "XrayDetectorFile" // &
                    charDetectorID

         if (xray_detectorFileNameTimeStamp) then
             fileName = trim (fileName) // "_" // trim (charTime)
         end if

         open (fileUnit, file = fileName, status = 'REPLACE')

         xray_detectorFilesID (detector) = fileUnit

     end if
  end do
!
!
!    ...Ready!
!
!
  return
end subroutine xray_openDetectorFiles
