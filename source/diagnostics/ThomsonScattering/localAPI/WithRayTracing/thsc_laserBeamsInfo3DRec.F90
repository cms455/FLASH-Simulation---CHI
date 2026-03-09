!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_laserBeamsInfo3DRec
!!
!! NAME
!!
!!  thsc_laserBeamsInfo3DRec
!!
!! SYNOPSIS
!!
!!  call thsc_laserBeamsInfo3DRec ()
!!
!! DESCRIPTION
!!
!!  Generates information about the laser beams for those domain geometries consisting formally of
!!  3D rectangular grids (cartesian). In here all laser beam information is generated that can be
!!  generated at initialization. Currently it contains the following:
!!
!!         1) Calculate the lens to target distance and incorporate some
!!            additional info (time duration) regarding the pulses associated
!!            with each laser beam.
!!
!!         2) Calculate basic information about the planar laser beam ray grid.
!!
!!         3) Calculate the unit vectors associated with both the semiaxes
!!            in the local target coordinate system (i.e. with origin on
!!            the center of the ellipse/rectangle).
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine thsc_laserBeamsInfo3DRec ()

  implicit none

  return
end subroutine thsc_laserBeamsInfo3DRec
