!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LightDetection/thsc_openDetectorFiles
!!
!! NAME
!!
!!  thsc_openDetectorFiles
!!
!! SYNOPSIS
!!
!!  call thsc_openDetectorFiles (real, intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Opens the detector files for recording screen rays for active ray beams only.
!!  To each detector there corresponds one file, characterized by the detector number and
!!  the current simulation time. Only the master processor opens the detector files. The
!!  names of the detector files is as follows:
!!
!!              <basenm> ThomsonDetectorFile <detectorID> _ <timeSimulation>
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
!!  1) Only detector files are opened for active beams. The detector number range is
!!     currently limited to 01-99. If this routine is called, then there is at least one
!!     active probe beam.
!!
!!  2) A runtime parameter exists which enables suppression of the _<timeSimulation> part
!!     of the detector file names. !DEV: What is it?
!!
!!***

subroutine thsc_openDetectorFiles (timeSimulation)

  use Driver_interface,    ONLY : Driver_abortFlash, Driver_getNStep

  use ThomsonScattering_data,ONLY : thsc_baseName,                  &
                                  thsc_beams,                     &
                                  thsc_detectorFileNameTimeStamp, &
                                  thsc_detectorFileAllowOverwrite, &
                                  thsc_detectorFilesID,           &
                                  thsc_lastDetectorFileStep,      &
                                  thsc_lastDetectorFileTime,      &
                                  thsc_spectrumFileNameTimeStamp, &
                                  thsc_computeSpectra,            &
                                  thsc_spectrumFileAllowOverwrite, &
                                  thsc_spectrumFilesID,           &
                                  thsc_lastSpectrumFileStep,      &
                                  thsc_lastSpectrumFileTime,      &
                                  thsc_meshComm,                  &
                                  thsc_globalMe,                  &
                                  thsc_numberOfBeams

#  include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "ThomsonScattering.h"
#include "Flash.h"

  real, intent (in) :: timeSimulation

  character (len = 2                ) :: charDetectorID
  character (len = 20               ) :: charTime
  character (len = MAX_STRING_LENGTH) :: fileName

  logical :: beamActive

  integer :: beam
  integer :: detector
  integer :: fileUnit
  integer :: nRaysBeam
  integer :: nstep
  integer :: error
  integer :: ut_getFreeFileUnit

  real    :: time2Launch
!
!
!   ...Prepare the time label (just in case).
!
!
  write (charTime,'(es20.3)') timeSimulation
  charTime = adjustl (charTime)  ! remove empty characters on left
#ifdef DEBUG_THOMSONSCATTERING
  print*,'thsc_openDetectorFiles called for timeSimulation ',trim(charTime),' @g',thsc_globalMe
#endif
!
!
!     ...Loop over all beams, assemble the file name for each active beam and
!        open the file.
!
!
  do beam = 1, thsc_numberOfBeams

     time2Launch  = thsc_beams (beam) % pulseStartingTime
     beamActive = (time2Launch <= timeSimulation)
     if (.NOT.beamActive) CYCLE
#ifdef DEBUG_THOMSONSCATTERING
  print*,'thsc_openDetectorFiles: beamActive before AllReduce is',beamActive,' @g',thsc_globalMe
#endif

!!$     nRaysBeam = thsc_beams (beam) % numberOfRays
     call MPI_AllReduce (thsc_beams (beam) % numberOfRays, nRaysBeam, 1, &
                         FLASH_INTEGER, MPI_SUM, & 
                         thsc_meshComm, error)

     beamActive = (time2Launch <= timeSimulation) .and. (nRaysBeam > 0)
#ifdef DEBUG_THOMSONSCATTERING
  print*,'thsc_openDetectorFiles: beamActive after AllReduce is',beamActive,' @g',thsc_globalMe
#endif

     if (beamActive) then
        thsc_lastDetectorFileTime = timeSimulation
        call Driver_getNStep(nstep)
        thsc_lastDetectorFileStep = nstep
         if (thsc_computeSpectra) then
            thsc_lastSpectrumFileTime = timeSimulation
            thsc_lastSpectrumFileStep = nstep
         end if
     end if

     if (thsc_globalMe /= MASTER_PE) CYCLE  ! only the master proc shall write!


     if (beamActive) then

         detector = thsc_beams (beam) % detector
         write (charDetectorID,'(I2.2)') detector

         fileUnit = ut_getFreeFileUnit ()

         fileName = trim (thsc_baseName)   // &
                    "ThomsonDetectorFile" // &
                    charDetectorID

         if (thsc_detectorFileNameTimeStamp) then
             fileName = trim (fileName) // "_" // trim (charTime)
         end if
#ifdef DEBUG_THOMSONSCATTERING
         print*,'thsc_openDetectorFiles to open unit detector file "',fileName,'" on unit',fileUnit
#endif

         if (thsc_detectorFileAllowOverwrite) then
            open (fileUnit, file = fileName, status = 'UNKNOWN')
         else
            open (fileUnit, file = fileName, status = 'NEW')
         end if

         thsc_detectorFilesID (detector) = fileUnit

         if (thsc_computeSpectra) then
            fileUnit = ut_getFreeFileUnit ()

            fileName = trim (thsc_baseName)   // &
                    "ThomsonSpectrumFile" // &
                    charDetectorID

            if (thsc_spectrumFileNameTimeStamp) then
               fileName = trim (fileName) // "_" // trim (charTime)
            end if
#ifdef DEBUG_THOMSONSCATTERING
            print*,'thsc_openDetectorFiles to open unit spectrum file "',fileName,'" on unit',fileUnit
#endif

            if (thsc_spectrumFileAllowOverwrite) then
               open (fileUnit, file = fileName, status = 'UNKNOWN')
            else
               open (fileUnit, file = fileName, status = 'NEW')
            end if
         else
            fileUnit = -1
         end if
         thsc_spectrumFilesID (detector) = fileUnit

     end if
  end do
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_openDetectorFiles
