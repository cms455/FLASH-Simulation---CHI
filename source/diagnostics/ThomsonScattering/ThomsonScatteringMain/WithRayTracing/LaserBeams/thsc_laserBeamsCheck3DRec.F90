!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/LaserBeams/thsc_laserBeamsCheck3DRec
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

  use Driver_interface,        ONLY : Driver_abortFlash

  use ThomsonScattering_data,  ONLY : thsc_domainXmax,         &
                                      thsc_domainXmin,         &
                                      thsc_domainYmax,         &
                                      thsc_domainYmin,         &
                                      thsc_domainZmax,         &
                                      thsc_domainZmin,         &
                                      thsc_laserBeams,         &
                                      thsc_maxRayCount,        &
                                      thsc_numberOfLaserBeams
  
  implicit none

#include "Flash.h"
#include "ThomsonScattering.h"
#include "constants.h"

  logical :: disjoint
  logical :: inDomain
  logical :: outOfDomain

  integer :: beam, otherBeam
  integer :: numberOfRays

  real    :: ex, ey, ez
  real    :: lensX, lensY, lensZ
  real    :: otherBeamTimeStart, otherBeamTimeEnd
  real    :: s1, s2
  real    :: targetX, targetY, targetZ
  real    :: timeStart, timeEnd
  real    :: u1x, u1y, u1z
  real    :: u2x, u2y, u2z
!
!
!     ...Loop over all laser beams.
!
!
  do beam = 1, thsc_numberOfLaserBeams

     lensX        = thsc_laserBeams (beam) % lensX
     lensY        = thsc_laserBeams (beam) % lensY
     lensZ        = thsc_laserBeams (beam) % lensZ
     numberOfRays = thsc_laserBeams (beam) % numberOfRays
     u1x          = thsc_laserBeams (beam) % semiAxisUnitMajorX
     u1y          = thsc_laserBeams (beam) % semiAxisUnitMajorY
     u1z          = thsc_laserBeams (beam) % semiAxisUnitMajorZ
     u2x          = thsc_laserBeams (beam) % semiAxisUnitMinorX
     u2y          = thsc_laserBeams (beam) % semiAxisUnitMinorY
     u2z          = thsc_laserBeams (beam) % semiAxisUnitMinorZ
     targetX      = thsc_laserBeams (beam) % targetX
     targetY      = thsc_laserBeams (beam) % targetY
     targetZ      = thsc_laserBeams (beam) % targetZ
     timeStart    = thsc_laserBeams (beam) % pulseStartingTime
     timeEnd      = thsc_laserBeams (beam) % pulseEndingTime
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
     s1 = thsc_laserBeams (beam) % targetSemiAxisMajor
     s2 = thsc_laserBeams (beam) % targetSemiAxisMinor

     ex = sqrt ( (s1 * u1x) ** 2 + (s2 * u2x) ** 2 )
     ey = sqrt ( (s1 * u1y) ** 2 + (s2 * u2y) ** 2 )
     ez = sqrt ( (s1 * u1z) ** 2 + (s2 * u2z) ** 2 )
!
!
!     ...Check, if laser beam elliptical target area is incident completely within domain.
!
!
     inDomain =      (targetX - ex >= thsc_domainXmin) &
               .and. (targetY - ey >= thsc_domainYmin) &
               .and. (targetZ - ez >= thsc_domainZmin) &
               .and. (targetX + ex <= thsc_domainXmax) &
               .and. (targetY + ey <= thsc_domainYmax) &
               .and. (targetZ + ez <= thsc_domainZmax)

     if (.not.inDomain) then
          call Driver_abortFlash ("thsc_laserBeamsCheck3DRec: Laser beam target (partially) outside of domain!")
     end if
!
!
!     ...Check, if laser beam elliptical lens area is completely outside of the domain.
!
!
     s1 = thsc_laserBeams (beam) % lensSemiAxisMajor
     s2 = thsc_laserBeams (beam) % lensSemiAxisMinor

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
          call Driver_abortFlash ("thsc_laserBeamsCheck3DRec: Laser beam lens (partially) inside the domain!")
     end if
!
!
!     ...Check, if laser beam has disjoint activation time with all other laser beams.
!
!
     do otherBeam = 1, thsc_numberOfLaserBeams

        if (otherBeam /= beam) then

            otherBeamTimeStart = thsc_laserBeams (otherBeam) % pulseStartingTime
            otherBeamTimeEnd   = thsc_laserBeams (otherBeam) % pulseEndingTime
            disjoint           = (otherBeamTimeEnd < timeStart) .or. (otherBeamTimeStart > timeEnd)

            if (.not.disjoint) then
                 call Driver_abortFlash ("thsc_laserBeamsCheck3DRec: Laser beams have overlapping activation times!")
            end if
        end if

     end do
!
!
!     ...Check, if complete laser beam would fit inside the maximum ray memory.
!
!
     if (numberOfRays > thsc_maxRayCount) then
         call Driver_abortFlash ("thsc_laserBeamsCheck3DRec: Laser beam rays do not fit in max ray memory!")
     end if

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_laserBeamsCheck3DRec
