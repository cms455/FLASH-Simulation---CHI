!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Spectrum/thsc_writeTimeStepSpectrum2Disk
!!
!! NAME
!!
!!  thsc_writeTimeStepSpectrum2Disk
!!
!! SYNOPSIS
!!
!!  call thsc_writeTimeStepSpectrum2Disk (integer, intent (in) :: detector, 
!!                                        real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  When calling this routine, the current time step Thomson spectrum is written to disk to
!!  a file labeled by the current time simulation. Only the master processor does the writing,
!!  hence this routine must be called after the global spectrum (over all nodes) has been
!!  assembled. There are 2 colums to be printed:
!!
!!      1st column: wavelengths (in nm) or frequencies (rad/s)
!!      2nd column: scattered power (in erg/s) or scattered spectral flux (in erg/(s*frequency)
!!
!! ARGUMENTS
!!
!!  detector       : the detector ID
!!  timeSimulation : current simulation time
!!
!! NOTES
!!
!!***

subroutine thsc_writeTimeStepSpectrum2Disk (detector, timeSimulation)

  use ThomsonScattering_data, ONLY : thsc_detectorFilesName,     &
                                     thsc_detectors,             &
                                     thsc_detectorWriteFormatLN, &
                                     thsc_globalComm,            &
                                     thsc_globalMe,              &
                                     thsc_nanometers2cm,         &
                                     thsc_scatteredPower

  use Driver_interface,       ONLY : Driver_abortFlash

  implicit none

#include "constants.h"
#include "Flash.h"

  integer, intent (in) :: detector
  real,    intent (in) :: timeSimulation

  character (len = 20               ) :: charTime
  character (len = MAX_STRING_LENGTH) :: fileName

  logical :: screenWavelengths

  integer :: fileUnit
  integer :: n, numberSpecPoints
  integer :: ut_getFreeFileUnit

  real, pointer :: omegas         (:)  ! declares these as 3 pointers
  real, pointer :: wavelengths    (:)  ! dynamic memory
!
!
!     ...Only the master writes the time step spectrum to disk.
!
!
  if (thsc_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Prepare the simulation time label.
!
!
  write (charTime,'(es20.3)') timeSimulation
  charTime = adjustl (charTime)  ! remove empty characters on left
!
!
!     ...Write the spectrum to the simulation time labeled appropriate file.
!
!
  fileName = thsc_detectorFilesName (detector)
  fileName = trim (adjustl (fileName))
  fileName = trim (fileName) // "_" // trim (charTime)
  fileUnit = ut_getFreeFileUnit ()

  open (fileUnit, file = fileName, form = 'FORMATTED', status = 'UNKNOWN')

  numberSpecPoints  = thsc_detectors (detector) % numberOfSpecPoints
  screenWavelengths = thsc_detectors (detector) % screenWavelengths
  omegas           => thsc_detectors (detector) % omegas
  wavelengths      => thsc_detectors (detector) % wavelengths     ! in nm

  if (screenWavelengths) then
!      write (fileUnit, thsc_detectorWriteFormatLN)    wavelengths         (1), &
!                                                      thsc_scatteredPower (1), &
!                                                      timeSimulation
      do n = 1, numberSpecPoints
         write (fileUnit, thsc_detectorWriteFormatLN) wavelengths (n), &
                                                      thsc_scatteredPower (n)
      end do
  else
!      write (fileUnit, thsc_detectorWriteFormatLN)    omegas              (1), &
!                                                      thsc_scatteredPower (1), &
!                                                      timeSimulation
      do n = 1, numberSpecPoints
         write (fileUnit, thsc_detectorWriteFormatLN) omegas (n), &
                                                      thsc_scatteredPower (n)
      end do
  end if

  NULLIFY (omegas, wavelengths)

  close (fileUnit)
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_writeTimeStepSpectrum2Disk
