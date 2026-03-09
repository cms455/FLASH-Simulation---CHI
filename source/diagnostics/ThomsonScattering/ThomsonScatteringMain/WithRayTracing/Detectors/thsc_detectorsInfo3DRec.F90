!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Detectors/thsc_detectorsInfo3DRec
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

  use Driver_interface,        ONLY : Driver_abortFlash

  use Logfile_interface,       ONLY : Logfile_stamp

  use ThomsonScattering_data,  ONLY : thsc_badTorsionAxis,      &
                                      thsc_detectors,           &
                                      thsc_Hz2rad,              &
                                      thsc_nanometers2cm,       &
                                      thsc_normalizedTolerance, &
                                      thsc_numberOfDetectors,   &
                                      thsc_orthogonalTolerance, &
                                      thsc_speedOfLight

  implicit none

#include "ThomsonScattering.h"
#include "Flash.h"
#include "constants.h"

  character (len = 1) :: torsionAxis

  integer :: detector
  integer :: n, nRays, nSpecPoints

  real    :: bProj, bProjInv
  real    :: bsizeInv
  real    :: bx, by, bz
  real    :: bxby, bxbz, bybz
  real    :: distanceLT
  real    :: lensSemiAxisMajor, lensSemiAxisMinor, lensSurfaceArea
  real    :: lensX, lensY, lensZ
  real    :: norm1, norm2
  real    :: omega, omegaHigh, omegaLow
  real    :: ortho12, ortho1b, ortho2b
  real    :: sinPhi, cosPhi
  real    :: target2LensMagnify
  real    :: targetSemiAxisMajor, targetSemiAxisMinor
  real    :: targetX, targetY, targetZ
  real    :: torsionAngle
  real    :: u1x, u1y, u1z
  real    :: u2x, u2y, u2z
  real    :: wavelength, wavelengthMin, wavelengthMax, wavelengthBin, wavelengthHigh, wavelengthLow
  real    :: x,y,z

  real, pointer :: omegas         (:)  ! declares these as
  real, pointer :: omegasBin      (:)  ! 3 pointers, each
  real, pointer :: scatteredPower (:)  ! pointing to a block
  real, pointer :: wavelengths    (:)  ! of dynamic memory
!
!
!     ...Loop over all detectors.
!
!
  do detector = 1, thsc_numberOfDetectors

     lensSemiAxisMajor   = thsc_detectors (detector) % lensSemiAxisMajor
     lensX               = thsc_detectors (detector) % lensX
     lensY               = thsc_detectors (detector) % lensY
     lensZ               = thsc_detectors (detector) % lensZ
     nRays               = thsc_detectors (detector) % numberOfRays
     targetSemiAxisMajor = thsc_detectors (detector) % targetSemiAxisMajor
     targetSemiAxisMinor = thsc_detectors (detector) % targetSemiAxisMinor
     targetX             = thsc_detectors (detector) % targetX
     targetY             = thsc_detectors (detector) % targetY
     targetZ             = thsc_detectors (detector) % targetZ
     torsionAngle        = thsc_detectors (detector) % semiAxisMajorTorsionAngle
     torsionAxis         = thsc_detectors (detector) % semiAxisMajorTorsionAxis
!
!
!     ...Set the dimensionality indicator of the detector.
!
!
     thsc_detectors (detector) % dimensionality = 3
!
!
!     ...Calculate distance from lens to target for each detector. Also set the detectors
!        statistical seed. This is the detector ID number.
!
!
     x = targetX - lensX
     y = targetY - lensY
     z = targetZ - lensZ

     distanceLT = sqrt (x * x + y * y + z * z)

     thsc_detectors (detector) % distanceLens2Target = distanceLT
     thsc_detectors (detector) % gridSeed            = detector
!
!
!     ...Calculate the magnification factor for target -> lens semiaxes. This magnification
!        factor will be needed to establish the detector grid data at the lens, since all the
!        detector grid data that has been stored is based on the target. Calculate and store
!        also the missing lens minor semiaxis length as well as the elliptical lens surface area.
!
!
     target2LensMagnify = lensSemiAxisMajor  / targetSemiAxisMajor
     lensSemiAxisMinor  = target2LensMagnify * targetSemiAxisMinor
     lensSurfaceArea    = PI * lensSemiAxisMinor * lensSemiAxisMajor

     thsc_detectors (detector) % lensSemiAxisMinor        = lensSemiAxisMinor
     thsc_detectors (detector) % lensSurfaceArea          = lensSurfaceArea
     thsc_detectors (detector) % target2LensMagnification = target2LensMagnify
!
!
!     ...Set up unit vectors in terms of the local target x,y,z-coordinate system (origin
!        coincides with origin of the two semiaxes inside elliptical target area).
!
!
     bx = lensX - targetX             ! vector pointing from target to lens
     by = lensY - targetY
     bz = lensZ - targetZ

     bSizeInv = 1.0 / distanceLT

     sinPhi = sin (torsionAngle)      ! torsion angle is in radians here
     cosPhi = cos (torsionAngle)

     select case (torsionAxis)

     case ('x')

       bxby  = bx * by
       bxbz  = bx * bz
       bProj = sqrt (by * by + bz * bz)

       if (bProj == 0.0) then
           call Driver_abortFlash ("thsc_detectorsInfo3DRec: Impossible detector torsion x-axis!")
       end if

       if (bProj * bSizeInv < thsc_badTorsionAxis) then
           call Logfile_stamp ('Bad detector torsion axis, but will proceed...','[thsc_detectorsInfo3DRec]')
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
           call Driver_abortFlash ("thsc_detectorsInfo3DRec: Impossible detector torsion y-axis!")
       else if (bProj * bSizeInv < thsc_badTorsionAxis) then
           call Logfile_stamp ('Bad detector torsion axis, but will proceed...','[thsc_detectorsInfo3DRec]')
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
           call Driver_abortFlash ("thsc_detectorsInfo3DRec: Impossible detector torsion z-axis!")
       else if (bProj * bSizeInv < thsc_badTorsionAxis) then
           call Logfile_stamp ('Bad detector torsion axis, but will proceed...','[thsc_detectorsInfo3DRec]')
       end if

       bProjInv = 1.0 / bProj

       u1x = bProjInv * (- bxbz * bSizeInv * cosPhi  -  by * sinPhi)
       u1y = bProjInv * (- bybz * bSizeInv * cosPhi  +  bx * sinPhi)
       u1z =    bProj * bSizeInv * cosPhi

       u2x = bProjInv * (  bxbz * bSizeInv * sinPhi  -  by * cosPhi)
       u2y = bProjInv * (  bybz * bSizeInv * sinPhi  +  bx * cosPhi)
       u2z =  - bProj * bSizeInv * sinPhi

     case default

       call Driver_abortFlash ("thsc_detectorsInfo3DRec: Invalid detector torsion axis!")

     end select
!
!
!     ...unit vector components are ready. Check for unit vector conditions and if ok
!        store into detectors array.
!
!
     norm1   = u1x * u1x  +  u1y * u1y  +  u1z * u1z
     norm2   = u2x * u2x  +  u2y * u2y  +  u2z * u2z
     ortho12 = u1x * u2x  +  u1y * u2y  +  u1z * u2z
     ortho1b = u1x *  bx  +  u1y *  by  +  u1z *  bz
     ortho2b = u2x *  bx  +  u2y *  by  +  u2z *  bz

     if (     (norm1 > 1.0 + thsc_normalizedTolerance) &
         .or. (norm1 < 1.0 - thsc_normalizedTolerance) ) then
          call Driver_abortFlash ("thsc_detectorsInfo3DRec: 1st elliptical unit vector not normalized!")
     end if

     if (     (norm2 > 1.0 + thsc_normalizedTolerance) &
         .or. (norm2 < 1.0 - thsc_normalizedTolerance) ) then
          call Driver_abortFlash ("thsc_detectorsInfo3DRec: 2nd elliptical unit vector not normalized!")
     end if

     if (     (ortho12 >   thsc_orthogonalTolerance) &
         .or. (ortho12 < - thsc_orthogonalTolerance) ) then
          call Driver_abortFlash ("thsc_detectorsInfo3DRec: 1st + 2nd elliptical unit vectors not orthogonal!")
     end if

     if (     (ortho1b >   thsc_orthogonalTolerance) &
         .or. (ortho1b < - thsc_orthogonalTolerance) ) then
          call Driver_abortFlash ("thsc_detectorsInfo3DRec: 1st elliptical unit + detector vectors not orthogonal!")
     end if

     if (     (ortho2b >   thsc_orthogonalTolerance) &
         .or. (ortho2b < - thsc_orthogonalTolerance) ) then
          call Driver_abortFlash ("thsc_detectorsInfo3DRec: 2nd elliptical unit + detector vectors not orthogonal!")
     end if

     thsc_detectors (detector) % semiAxisUnitMajorX = u1x
     thsc_detectors (detector) % semiAxisUnitMajorY = u1y
     thsc_detectors (detector) % semiAxisUnitMajorZ = u1z
     thsc_detectors (detector) % semiAxisUnitMinorX = u2x
     thsc_detectors (detector) % semiAxisUnitMinorY = u2y
     thsc_detectors (detector) % semiAxisUnitMinorZ = u2z
!
!
!     ...Set up the recording wavelenths and angular frequencies for the detector and also
!        initialize the detectors spectrum to zero.
!
!
     nSpecPoints    = thsc_detectors (detector) % numberOfSpecPoints
     wavelengthMin  = thsc_detectors (detector) % wavelengthMin
     wavelengthMax  = thsc_detectors (detector) % wavelengthMax
     wavelengthBin  = (wavelengthMax - wavelengthMin) / real (nSpecPoints - 1)

     thsc_detectors (detector) % wavelengthBin = wavelengthBin

     omegas         => thsc_detectors (detector) % omegas                      ! sets pointer arrays
     omegasBin      => thsc_detectors (detector) % omegasBin                   ! bounds equal to
     scatteredPower => thsc_detectors (detector) % scatteredPower              ! their targets, i.e
     wavelengths    => thsc_detectors (detector) % wavelengths                 ! 1:nSpecPoints
!
!
!     ...Fill in the arrays. Do the n = 1 point (for omegas) and n = nSpecPoints (for omegasBin)
!        separately. The omegas and omegasBin are defined as follows (note the sizes of the omegas):
!
!
!        |----------------|----------------|---------------- .... ----------------|----------------|
!    omegas (1)   >   omegas (2)   >   omegas (3)                             omegas (n-1)  >  omegas (n)
!
!        |  omegasBin (1) |  omegasBin (2) |  omegasBin (3) |                     | omegasBin (n-1)| omegasBin (n)|
!
!
!        Note the extra needed omegas (n+1) at the end to calculate the omegasBin (n) value.
!
!
     wavelength     = wavelengthMin
     omega          = thsc_Hz2rad * (thsc_speedOfLight / wavelength)
     wavelength     = wavelength / thsc_nanometers2cm
     omegas         (1) = omega
     scatteredPower (1) = 0.0
     wavelengths    (1) = wavelength

     do n = 2, nSpecPoints

        wavelength     = wavelengthMin + (n - 1) * wavelengthBin               ! in cm
        omega          = thsc_Hz2rad * (thsc_speedOfLight / wavelength)        ! in rad/s
        wavelength     = wavelength / thsc_nanometers2cm                       ! in nm
        omegas         (n)     = omega                                         ! assigns values
        omegasBin      (n - 1) = omegas (n - 1) - omegas (n) ! bin freq range  ! to the targets,
        scatteredPower (n)     = 0.0                                           ! i.e. to the arrays
        wavelengths    (n)     = wavelength                                    ! in the thsc_detectors

     end do

     wavelength     = wavelengthMax + wavelengthBin
     omega          = thsc_Hz2rad * (thsc_speedOfLight / wavelength)           ! this is the omega (n+1)
     omegasBin (nSpecPoints) = omegas (nSpecPoints) - omega

     NULLIFY (omegas, omegasBin, scatteredPower, wavelengths)

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_detectorsInfo3DRec
