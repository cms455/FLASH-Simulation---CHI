!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_writeSpectra2Disk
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

  implicit none

  return
end subroutine thsc_writeSpectra2Disk
