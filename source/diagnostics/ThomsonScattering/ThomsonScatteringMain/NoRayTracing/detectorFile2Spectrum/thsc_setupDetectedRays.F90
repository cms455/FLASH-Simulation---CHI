!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/detectorFile2Spectrum/thsc_setupDetectedRays
!!
!! NAME
!!
!!  thsc_setupDetectedRays
!!
!! SYNOPSIS
!!
!!  call thsc_setupDetectedRays ()
!!
!! DESCRIPTION
!!
!!  Sets up the detected rays, which means to allocate the needed detected ray array.
!!  The detected rays are used to accumulate rays on the detector(s).
!!  The routine also sets up and commits a mpi type structure corresponding to the
!!  detected rays, which will be used when sending detected rays between processors.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

Module thsc_setupDetectedRays_mod

contains

  subroutine thsc_setupDetectedRays ()
  implicit none
end subroutine thsc_setupDetectedRays
end Module thsc_setupDetectedRays_mod
