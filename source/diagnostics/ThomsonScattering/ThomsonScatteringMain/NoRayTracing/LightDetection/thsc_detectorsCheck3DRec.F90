!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LightDetection/thsc_detectorsCheck3DRec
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
!!  Currently it contains no real checks.
!!
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!  Uncomment the lines beginning with "!!$" to start implementing something.
!!***

subroutine thsc_detectorsCheck3DRec ()

!!$  use Driver_interface,      ONLY : Driver_abortFlash
!!$
!!$  use ThomsonScattering_data,    ONLY : thsc_detectors,         &
!!$                                    thsc_numberOfDetectors
  
  implicit none

!!$  integer :: detector
!!$
!!$  real    :: centerX, centerY, centerZ
!
!
!     ...Loop over all detectors.
!
!
!!$  do detector = 1, thsc_numberOfDetectors
!!$
!!$     centerX    = thsc_detectors (detector) % centerX
!!$     centerY    = thsc_detectors (detector) % centerY
!!$     centerZ    = thsc_detectors (detector) % centerZ
!!$
!!$
!!$  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_detectorsCheck3DRec
