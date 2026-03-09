!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_addSpectrum2Detector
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

  implicit none

  integer, intent (in) :: detector

  return
end subroutine thsc_addSpectrum2Detector
