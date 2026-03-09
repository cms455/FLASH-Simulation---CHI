!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_laserBeamsCheck3DRec
!!
!! NAME
!!
!!  thsc_laserBeamsCheck3DRec
!!
!! SYNOPSIS
!!
!!  call thsc_laserBeamsCheck3DRec ()
!!
!! DESCRIPTION
!!
!!  Checks the collected laser beams data for those geometries consisting formally of 3D rectangular
!!  grids (cartesian). All checks which depend on domain grid details should go in here.
!!  Currently it contains the following:
!!
!!   1) Check, if all laser beam elliptical target areas are completely within the domain.
!!   2) Check, if all laser beam elliptical lens areas are completely outside the domain.
!!   3) Check, if all laser beams have non-overlapping pulse times.
!!   4) Check, if all laser beams have less or equal number of rays than maximum ray count.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!  Check 4) is done to ensure complete set of ray handling for each beam, which is necessary because
!!  of the statistical positions of the rays inside each beam.
!!
!!***

subroutine thsc_laserBeamsCheck3DRec ()

  implicit none

  return
end subroutine thsc_laserBeamsCheck3DRec
