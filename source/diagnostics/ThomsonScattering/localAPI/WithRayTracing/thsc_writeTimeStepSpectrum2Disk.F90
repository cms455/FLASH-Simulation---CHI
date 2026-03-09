!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_writeTimeStepSpectrum2Disk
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

  implicit none

  integer, intent (in) :: detector
  real,    intent (in) :: timeSimulation

  return
end subroutine thsc_writeTimeStepSpectrum2Disk
