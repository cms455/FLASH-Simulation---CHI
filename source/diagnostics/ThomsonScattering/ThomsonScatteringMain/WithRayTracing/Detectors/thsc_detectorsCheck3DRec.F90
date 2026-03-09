!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Detectors/thsc_detectorsCheck3DRec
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

  use Driver_interface,        ONLY : Driver_abortFlash

  use ThomsonScattering_data,  ONLY : thsc_detectors,         &
                                      thsc_domainXmax,        &
                                      thsc_domainXmin,        &
                                      thsc_domainYmax,        &
                                      thsc_domainYmin,        &
                                      thsc_domainZmax,        &
                                      thsc_domainZmin,        &
                                      thsc_numberOfDetectors
  
  implicit none

#include "Flash.h"
#include "ThomsonScattering.h"
#include "constants.h"

  logical :: inDomain
  logical :: outOfDomain

  integer :: detector

  real    :: ex, ey, ez
  real    :: lensX, lensY, lensZ
  real    :: s1, s2
  real    :: targetX, targetY, targetZ
  real    :: u1x, u1y, u1z
  real    :: u2x, u2y, u2z
!
!
!     ...Loop over all detectors.
!
!
  do detector = 1, thsc_numberOfDetectors

     lensX    = thsc_detectors (detector) % lensX
     lensY    = thsc_detectors (detector) % lensY
     lensZ    = thsc_detectors (detector) % lensZ
     u1x      = thsc_detectors (detector) % semiAxisUnitMajorX
     u1y      = thsc_detectors (detector) % semiAxisUnitMajorY
     u1z      = thsc_detectors (detector) % semiAxisUnitMajorZ
     u2x      = thsc_detectors (detector) % semiAxisUnitMinorX
     u2y      = thsc_detectors (detector) % semiAxisUnitMinorY
     u2z      = thsc_detectors (detector) % semiAxisUnitMinorZ
     targetX  = thsc_detectors (detector) % targetX
     targetY  = thsc_detectors (detector) % targetY
     targetZ  = thsc_detectors (detector) % targetZ
!
!
!     ...The elliptical crossection:
!        --------------------------
!
!        The implicit form of the elliptical target boundary curve is:
!
!              e = s1 * u1 * cos (t)  +  s2 * u2 * sin (t)
!
!        where u1,u2 stand for the two semiaxis unit vectors in the local target coordinate
!        system, s1,s2 are the two semiaxes lengths, 'e' is a vector on the elliptical boundary
!        and 't' is the implicit parameter ranging from 0 to 2pi. Differentiating this
!        equation with respect to 't' we obtain:
!
!                     t = arctan ( [s2 * u2] / [s1 * u1] )
!
!        which, when simplifying, leads to the simple minimax equation:
!
!                  e (min,max) = +/- sqrt ([s1 *u1]^2 + [s2 *u2]^2)
!
!        or, in component form:
!
!                 ex (min,max) = +/- sqrt ([s1 *u1x]^2 + [s2 *u2x]^2)
!                 ey (min,max) = +/- sqrt ([s1 *u1y]^2 + [s2 *u2y]^2)
!                 ez (min,max) = +/- sqrt ([s1 *u1z]^2 + [s2 *u2z]^2)
!
!        Since the domain boundaries are in terms of the global coordinate system, we need
!        to convert the elliptical curve points from the local to the global coordinate
!        system via:
!
!                                E = e + T
!
!        where T is the position of the target center. The results of E will then
!        be tested against the domain boundaries.
!
!
     s1 = thsc_detectors (detector) % targetSemiAxisMajor
     s2 = thsc_detectors (detector) % targetSemiAxisMinor

     ex = sqrt ( (s1 * u1x) ** 2 + (s2 * u2x) ** 2 )
     ey = sqrt ( (s1 * u1y) ** 2 + (s2 * u2y) ** 2 )
     ez = sqrt ( (s1 * u1z) ** 2 + (s2 * u2z) ** 2 )
!
!
!     ...Check, if detector elliptical target area is incident completely within domain.
!
!
     inDomain =      (targetX - ex >= thsc_domainXmin) &
               .and. (targetY - ey >= thsc_domainYmin) &
               .and. (targetZ - ez >= thsc_domainZmin) &
               .and. (targetX + ex <= thsc_domainXmax) &
               .and. (targetY + ey <= thsc_domainYmax) &
               .and. (targetZ + ez <= thsc_domainZmax)

     if (.not.inDomain) then
          call Driver_abortFlash ("thsc_detectorsCheck3DRec: Detector target (partially) outside of domain!")
     end if
!
!
!     ...Check, if detector elliptical lens area is completely outside of the domain.
!
!
     s1 = thsc_detectors (detector) % lensSemiAxisMajor
     s2 = thsc_detectors (detector) % lensSemiAxisMinor

     ex = sqrt ( (s1 * u1x) ** 2 + (s2 * u2x) ** 2 )
     ey = sqrt ( (s1 * u1y) ** 2 + (s2 * u2y) ** 2 )
     ez = sqrt ( (s1 * u1z) ** 2 + (s2 * u2z) ** 2 )

     outOfDomain =     (lensX - ex > thsc_domainXmax) &
                  .or. (lensY - ey > thsc_domainYmax) &
                  .or. (lensZ - ez > thsc_domainZmax) &
                  .or. (lensX + ex < thsc_domainXmin) &
                  .or. (lensY + ey < thsc_domainYmin) &
                  .or. (lensZ + ez < thsc_domainZmin)

     if (.not.outOfDomain) then
!          call Driver_abortFlash ("thsc_detectorsCheck3DRec: Detector lens (partially) inside the domain!")
     end if

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_detectorsCheck3DRec
