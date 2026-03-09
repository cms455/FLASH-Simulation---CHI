!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Spectrum/thsc_writeSpectra2Disk
!!
!! NAME
!!
!!  thsc_writeSpectra2Disk
!!
!! SYNOPSIS
!!
!!  call thsc_writeSpectra2Disk ()
!!
!! DESCRIPTION
!!
!!  When calling this routine, all Thomson spectra for all laser/detector pairs have been calculated.
!!  The master processor commits them to disk to their appropriate detector files. There are 2 colums
!!  to be printed:
!!
!!          !st column: wavelengths (in nm) or frequencies (rad/s)
!!          2nd column: scattered power
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!          
!!***

subroutine thsc_writeSpectra2Disk ()

  use ThomsonScattering_data, ONLY : thsc_detectorFilesName,     &
                                     thsc_detectors,             &
                                     thsc_detectorWriteFormatLN, &
                                     thsc_globalComm,            &
                                     thsc_globalMe,              &
                                     thsc_monitorFileUnit,       &
                                     thsc_nanometers2cm,         &
                                     thsc_numberOfDetectors,     &
                                     thsc_totalScatteredPower

  use Driver_interface,       ONLY : Driver_abortFlash

  implicit none

#include "constants.h"
#include "Flash.h"

  character (len = MAX_STRING_LENGTH) :: fileName

  logical :: screenWavelengths

  integer :: detector
  integer :: fileUnit
  integer :: n, numberSpecPoints
  integer :: ut_getFreeFileUnit

  real    :: powerRecorded

  real, pointer :: omegas         (:)  ! declares these as 3 pointers
  real, pointer :: scatteredPower (:)  ! each pointing to a block of
  real, pointer :: wavelengths    (:)  ! dynamic memory
!
!
!     ...Only the master writes the spectra to disk.
!
!
  if (thsc_globalMe /= MASTER_PE) then
      return
  end if
!
!
!     ...Loop over all detectors and write the spectra to the appropriate files.
!
!
  do detector = 1, thsc_numberOfDetectors

     fileName = thsc_detectorFilesName (detector)
     fileName = trim (adjustl (fileName))
     fileUnit = ut_getFreeFileUnit ()

     open (fileUnit, file = fileName, form = 'FORMATTED', status = 'UNKNOWN')

     numberSpecPoints  = thsc_detectors (detector) % numberOfSpecPoints
     screenWavelengths = thsc_detectors (detector) % screenWavelengths
     omegas           => thsc_detectors (detector) % omegas
     scatteredPower   => thsc_detectors (detector) % scatteredPower
     wavelengths      => thsc_detectors (detector) % wavelengths     ! in nm

     if (screenWavelengths) then
         do n = 1, numberSpecPoints
            write (fileUnit, thsc_detectorWriteFormatLN) wavelengths (n), scatteredPower (n)
         end do
     else
         do n = 1, numberSpecPoints
            write (fileUnit, thsc_detectorWriteFormatLN) omegas (n), scatteredPower (n)
         end do
     end if

     powerRecorded = sum (scatteredPower (1:numberSpecPoints))
     thsc_totalScatteredPower = thsc_totalScatteredPower + powerRecorded

     write (thsc_monitorFileUnit,'(a,i5,es20.10)') ' detector #, power recorded = ', &
                                                     detector,   powerRecorded

     NULLIFY (omegas, scatteredPower, wavelengths)

     close (fileUnit)

  end do

  write (thsc_monitorFileUnit,'(a,es20.10)') ' Total power scattered = ',thsc_totalScatteredPower
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_writeSpectra2Disk
