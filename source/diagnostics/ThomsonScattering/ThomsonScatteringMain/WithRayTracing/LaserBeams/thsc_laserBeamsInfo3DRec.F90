!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/LaserBeams/thsc_laserBeamsInfo3DRec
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

  use Driver_interface,        ONLY : Driver_abortFlash

  use Logfile_interface,       ONLY : Logfile_stamp

  use ThomsonScattering_data,  ONLY : thsc_badTorsionAxis,        &
                                      thsc_Hz2rad,                &
                                      thsc_laserBeams,            &
                                      thsc_normalizedTolerance,   &
                                      thsc_numberOfLaserBeams,    &
                                      thsc_orthogonalTolerance,   &
                                      thsc_pulseNumberOfSections, &
                                      thsc_pulses,                &
                                      thsc_speedOfLight

  implicit none

#include "ThomsonScattering.h"
#include "Flash.h"
#include "constants.h"

  character (len = 1) :: torsionAxis

  integer :: beam
  integer :: lastSection
  integer :: nRays
  integer :: pulseNumber

  real    :: beamLength
  real    :: beginTime, endTime
  real    :: bProj, bProjInv
  real    :: bsizeInv
  real    :: bx, by, bz
  real    :: bxby, bxbz, bybz
  real    :: lensSemiAxisMajor, lensSemiAxisMinor
  real    :: lensX, lensY, lensZ
  real    :: norm1, norm2
  real    :: omega
  real    :: ortho12, ortho1b, ortho2b
  real    :: sinPhi, cosPhi
  real    :: target2LensMagnify
  real    :: targetSemiAxisMajor, targetSemiAxisMinor
  real    :: targetX, targetY, targetZ
  real    :: torsionAngle
  real    :: u1x, u1y, u1z
  real    :: u2x, u2y, u2z
  real    :: wavelength
  real    :: x,y,z
!
!
!     ...Loop over all beams.
!
!
  do beam = 1, thsc_numberOfLaserBeams

     lensSemiAxisMajor   = thsc_laserBeams (beam) % lensSemiAxisMajor
     lensX               = thsc_laserBeams (beam) % lensX
     lensY               = thsc_laserBeams (beam) % lensY
     lensZ               = thsc_laserBeams (beam) % lensZ
     nRays               = thsc_laserBeams (beam) % numberOfRays
     pulseNumber         = thsc_laserBeams (beam) % pulseNumber
     targetSemiAxisMajor = thsc_laserBeams (beam) % targetSemiAxisMajor
     targetSemiAxisMinor = thsc_laserBeams (beam) % targetSemiAxisMinor
     targetX             = thsc_laserBeams (beam) % targetX
     targetY             = thsc_laserBeams (beam) % targetY
     targetZ             = thsc_laserBeams (beam) % targetZ
     torsionAngle        = thsc_laserBeams (beam) % semiAxisMajorTorsionAngle
     torsionAxis         = thsc_laserBeams (beam) % semiAxisMajorTorsionAxis
!
!
!     ...Set the dimensionality indicator of the beam.
!
!
     thsc_laserBeams (beam) % dimensionality = 3
!
!
!     ...Calculate distance from lens to target and pulse time bounds for each beam.
!        Also set the beam's initial statistical seed. This is equal to the laser beam ID - 1.
!
!
     x = targetX - lensX
     y = targetY - lensY
     z = targetZ - lensZ

     beamLength = sqrt (x * x + y * y + z * z)

     lastSection = thsc_pulseNumberOfSections (pulseNumber)
     beginTime   = thsc_pulses (1,             pulseNumber) % pulseTime
     endTime     = thsc_pulses (lastSection,   pulseNumber) % pulseTime

     thsc_laserBeams (beam) % distanceLens2Target = beamLength
     thsc_laserBeams (beam) % pulseStartingTime   = beginTime
     thsc_laserBeams (beam) % pulseEndingTime     = endTime
     thsc_laserBeams (beam) % gridSeed            = beam - 1
!
!
!     ...Calculate the magnification factor for target -> lens semiaxes. This magnification
!        factor will be needed to establish the beam grid data at the lens, since all the
!        beam grid data that has been stored is based on the target. Calculate and store
!        also the missing lens minor semiaxis length.
!
!
     target2LensMagnify = lensSemiAxisMajor  / targetSemiAxisMajor
     lensSemiAxisMinor  = target2LensMagnify * targetSemiAxisMinor

     thsc_laserBeams (beam) % lensSemiAxisMinor        = lensSemiAxisMinor
     thsc_laserBeams (beam) % target2LensMagnification = target2LensMagnify
!
!
!     ...Set up unit vectors in terms of the local target x,y,z-coordinate system (origin
!        coincides with origin of the two semiaxes inside elliptical target area).
!
!
     bx = lensX - targetX         ! beam vector pointing from target to lens
     by = lensY - targetY
     bz = lensZ - targetZ

     bSizeInv = 1.0 / beamLength

     sinPhi = sin (torsionAngle)          ! torsion angle is in radians here
     cosPhi = cos (torsionAngle)

     select case (torsionAxis)

     case ('x')

       bxby  = bx * by
       bxbz  = bx * bz
       bProj = sqrt (by * by + bz * bz)

       if (bProj == 0.0) then
           call Driver_abortFlash ("thsc_laserBeamsInfo3DRec: Impossible beam torsion z-axis!")
       end if

       if (bProj * bSizeInv < thsc_badTorsionAxis) then
           call Logfile_stamp ('Bad beam torsion axis, but will proceed...','[thsc_laserBeamsInfo3DRec]')
       end if

       bProjInv = 1.0 / bProj

       u1x =    bProj * bSizeInv * cosPhi
       u1y = bProjInv * (- bxby * bSizeInv * cosPhi  -  bz * sinPhi)
       u1z = bProjInv * (- bxbz * bSizeInv * cosPhi  +  by * sinPhi)

       u2x =  - bProj * bSizeInv * sinPhi
       u2y = bProjInv * (  bxby * bSizeInv * sinPhi  -  bz * cosPhi)
       u2z = bProjInv * (  bxbz * bSizeInv * sinPhi  +  by * cosPhi)

     case ('y')

       bxby  = bx * by
       bybz  = by * bz
       bProj = sqrt (bx * bx + bz * bz)

       if (bProj == 0.0) then
           call Driver_abortFlash ("thsc_laserBeamsInfo3DRec: Impossible beam torsion y-axis!")
       else if (bProj * bSizeInv < thsc_badTorsionAxis) then
           call Logfile_stamp ('Bad beam torsion axis, but will proceed...','[thsc_laserBeamsInfo3DRec]')
       end if

       bProjInv = 1.0 / bProj

       u1x = bProjInv * (- bxby * bSizeInv * cosPhi  +  bz * sinPhi)
       u1y =    bProj * bSizeInv * cosPhi
       u1z = bProjInv * (- bybz * bSizeInv * cosPhi  -  bx * sinPhi)

       u2x = bProjInv * (  bxby * bSizeInv * sinPhi  +  bz * cosPhi)
       u2y =  - bProj * bSizeInv * sinPhi
       u2z = bProjInv * (  bybz * bSizeInv * sinPhi  -  bx * cosPhi)

     case ('z')

       bxbz  = bx * bz
       bybz  = by * bz
       bProj = sqrt (bx * bx + by * by)

       if (bProj == 0.0) then
           call Driver_abortFlash ("thsc_laserBeamsInfo3DRec: Impossible beam torsion z-axis!")
       else if (bProj * bSizeInv < thsc_badTorsionAxis) then
           call Logfile_stamp ('Bad beam torsion axis, but will proceed...','[thsc_laserBeamsInfo3DRec]')
       end if

       bProjInv = 1.0 / bProj

       u1x = bProjInv * (- bxbz * bSizeInv * cosPhi  -  by * sinPhi)
       u1y = bProjInv * (- bybz * bSizeInv * cosPhi  +  bx * sinPhi)
       u1z =    bProj * bSizeInv * cosPhi

       u2x = bProjInv * (  bxbz * bSizeInv * sinPhi  -  by * cosPhi)
       u2y = bProjInv * (  bybz * bSizeInv * sinPhi  +  bx * cosPhi)
       u2z =  - bProj * bSizeInv * sinPhi

     case default

       call Driver_abortFlash ("thsc_laserBeamsInfo3DRec: Invalid beam torsion axis!")

     end select
!
!
!     ...unit vector components are ready. Check for unit vector conditions and if ok
!        store into laser beams array.
!
!
     norm1   = u1x * u1x  +  u1y * u1y  +  u1z * u1z
     norm2   = u2x * u2x  +  u2y * u2y  +  u2z * u2z
     ortho12 = u1x * u2x  +  u1y * u2y  +  u1z * u2z
     ortho1b = u1x *  bx  +  u1y *  by  +  u1z *  bz
     ortho2b = u2x *  bx  +  u2y *  by  +  u2z *  bz

     if (     (norm1 > 1.0 + thsc_normalizedTolerance) &
         .or. (norm1 < 1.0 - thsc_normalizedTolerance) ) then
          call Driver_abortFlash ("thsc_laserBeamsInfo3DRec: 1st elliptical unit vector not normalized!")
     end if

     if (     (norm2 > 1.0 + thsc_normalizedTolerance) &
         .or. (norm2 < 1.0 - thsc_normalizedTolerance) ) then
          call Driver_abortFlash ("thsc_laserBeamsInfo3DRec: 2nd elliptical unit vector not normalized!")
     end if

     if (     (ortho12 >   thsc_orthogonalTolerance) &
         .or. (ortho12 < - thsc_orthogonalTolerance) ) then
          call Driver_abortFlash ("thsc_laserBeamsInfo3DRec: 1st + 2nd elliptical unit vectors not orthogonal!")
     end if

     if (     (ortho1b >   thsc_orthogonalTolerance) &
         .or. (ortho1b < - thsc_orthogonalTolerance) ) then
          call Driver_abortFlash ("thsc_laserBeamsInfo3DRec: 1st elliptical unit + beam vectors not orthogonal!")
     end if

     if (     (ortho2b >   thsc_orthogonalTolerance) &
         .or. (ortho2b < - thsc_orthogonalTolerance) ) then
          call Driver_abortFlash ("thsc_laserBeamsInfo3DRec: 2nd elliptical unit + beam vectors not orthogonal!")
     end if

     thsc_laserBeams (beam) % semiAxisUnitMajorX = u1x
     thsc_laserBeams (beam) % semiAxisUnitMajorY = u1y
     thsc_laserBeams (beam) % semiAxisUnitMajorZ = u1z
     thsc_laserBeams (beam) % semiAxisUnitMinorX = u2x
     thsc_laserBeams (beam) % semiAxisUnitMinorY = u2y
     thsc_laserBeams (beam) % semiAxisUnitMinorZ = u2z
!
!
!     ...Calculate the angular frequency for the laser beam.
!
!
     wavelength = thsc_laserBeams (beam) % wavelength                  ! in cm
     omega      = thsc_Hz2rad * (thsc_speedOfLight / wavelength)       ! in rad/s

     thsc_laserBeams (beam) % omega = omega

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_laserBeamsInfo3DRec
