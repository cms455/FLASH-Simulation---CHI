!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_detectorsInfo3DRec
!!
!! NAME
!!
!!  thsc_detectorsInfo3DRec
!!
!! SYNOPSIS
!!
!!  call thsc_detectorsInfo3DRec ()
!!
!! DESCRIPTION
!!
!!  Generates information about the detectors for those domain geometries consisting formally of
!!  3D rectangular grids (cartesian). In here all detector information is generated that can be
!!  generated at initialization. Currently it contains the following:
!!
!!         1) Calculate the lens to target distance.
!!
!!         2) Calculate basic information about the planar detector ray grid.
!!
!!         3) Calculate the unit vectors associated with both the semiaxes
!!            in the local target coordinate system (i.e. with origin on
!!            the center of the ellipse).
!!
!!         4) Set up the recording wavelenths and angular frequencies for the
!!            detector and initialize the scattered power to zero.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine thsc_detectorsInfo3DRec ()

  implicit none

  return
end subroutine thsc_detectorsInfo3DRec
