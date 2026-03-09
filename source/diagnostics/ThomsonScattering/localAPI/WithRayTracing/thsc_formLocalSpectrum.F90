!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_formLocalSpectrum
!!
!! NAME
!!
!!  thsc_formLocalSpectrum
!!
!! SYNOPSIS
!!
!!  call thsc_formLocalSpectrum (integer, intent (in) :: laserBeam,
!!                               integer, intent (in) :: detector)
!!
!! DESCRIPTION
!!
!!  The complete local interaction cell information for the current laser/detector pair is combined
!!  to form the local spectrum.
!!
!! ARGUMENTS
!!
!!  laserBeam : the laser beam ID
!!  detector  : the detector ID
!!
!! NOTES
!!          
!!***

subroutine thsc_formLocalSpectrum (laserBeam, detector)

  implicit none

  integer, intent (in) :: laserBeam
  integer, intent (in) :: detector

  return
end subroutine thsc_formLocalSpectrum
