!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_detectorsCheck3DRec
!!
!! NAME
!!
!!  thsc_detectorsCheck3DRec
!!
!! SYNOPSIS
!!
!!  call thsc_detectorsCheck3DRec ()
!!
!! DESCRIPTION
!!
!!  Checks the collected detectors data for those geometries consisting formally of 3D rectangular
!!  grids (cartesian). All checks which depend on domain grid details should go in here.
!!  Currently it contains the following:
!!
!!   1) Check, if all detector elliptical target areas are completely within the domain.
!!   2) Check, if all detector elliptical lens areas are completely outside the domain.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine thsc_detectorsCheck3DRec ()

  implicit none

  return
end subroutine thsc_detectorsCheck3DRec
