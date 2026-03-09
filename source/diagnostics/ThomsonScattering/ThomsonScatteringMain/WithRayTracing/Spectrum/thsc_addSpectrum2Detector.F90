!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Spectrum/thsc_addSpectrum2Detector
!!
!! NAME
!!
!!  thsc_addSpectrum2Detector
!!
!! SYNOPSIS
!!
!!  call thsc_addSpectrum2Detector (integer, intent (in) :: detector)
!!
!! DESCRIPTION
!!
!!  The global Thomson spectrum for a specific laser/detector pair and for the current timestep is
!!  added to the detectors spectrum. Only the master processor does this.
!!
!! ARGUMENTS
!!
!!  detector  : the detector ID
!!
!! NOTES
!!          
!!***

subroutine thsc_addSpectrum2Detector (detector)

  use ThomsonScattering_data, ONLY : thsc_detectors,        &
                                     thsc_globalComm,       &
                                     thsc_globalMe,         &
                                     thsc_scatteredPower

  use Logfile_interface,      ONLY : Logfile_stamp

  use Driver_interface,       ONLY : Driver_abortFlash

  implicit none

#include "constants.h"
#include "Flash.h"

  integer, intent (in) :: detector

  integer :: n, nSpecPoints
  integer :: spectrumSize

  real, pointer :: scatteredPower (:)
!
!
!     ...Only the master adds the global spectrum to the detector.
!
!
  if (thsc_globalMe /= MASTER_PE) then
      return
  end if
!
!
!     ...Check, if size of global spectrum and size of detector spectrum match.
!
!
  spectrumSize = size (thsc_scatteredPower)
  nSpecPoints  = thsc_detectors (detector) % numberOfSpecPoints

  if (spectrumSize /= nSpecPoints) then
      call Driver_abortFlash ('[thsc_addSpectrum2Detector] ERROR: global and detector spectrum size mismatch!')
  end if
!
!
!     ...Everything ok. Add the global timestep spectrum to the detector spectrum.
!
!
  scatteredPower => thsc_detectors (detector) % scatteredPower

  do n = 1, nSpecPoints
     scatteredPower (n) = scatteredPower (n) + thsc_scatteredPower (n)
  end do

  NULLIFY (scatteredPower)
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_addSpectrum2Detector
