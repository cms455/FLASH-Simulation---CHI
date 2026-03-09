!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/LaserBeams/thsc_initializeLaserBeams
!!
!! NAME
!!
!!  thsc_initializeLaserBeams
!!
!! SYNOPSIS
!!
!!  call thsc_initializeLaserBeams ()
!!
!! DESCRIPTION
!!
!!  Initializes the laser beams.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine thsc_initializeLaserBeams ()

  use ThomsonScattering_data,  ONLY : thsc_laserBeams,         &
                                      thsc_notSetInteger,      &
                                      thsc_notSetReal,         &
                                      thsc_numberOfLaserBeams
  implicit none

  integer :: beam
!
!
!     ...Do the initialization.
!
!
  do beam = 1, thsc_numberOfLaserBeams

     thsc_laserBeams (beam) % crossSectionFunctionType  = ' '
     thsc_laserBeams (beam) % dimensionality            = thsc_notSetInteger
     thsc_laserBeams (beam) % distanceLens2Target       = thsc_notSetReal
     thsc_laserBeams (beam) % frequency                 = thsc_notSetReal
     thsc_laserBeams (beam) % gaussianCenterMajor       = thsc_notSetReal
     thsc_laserBeams (beam) % gaussianCenterMinor       = thsc_notSetReal
     thsc_laserBeams (beam) % gaussianExponent          = thsc_notSetReal
     thsc_laserBeams (beam) % gaussianRadiusMajor       = thsc_notSetReal
     thsc_laserBeams (beam) % gaussianRadiusMinor       = thsc_notSetReal
     thsc_laserBeams (beam) % gridSeed                  = thsc_notSetInteger
     thsc_laserBeams (beam) % lensSemiAxisMajor         = thsc_notSetReal
     thsc_laserBeams (beam) % lensSemiAxisMinor         = thsc_notSetReal
     thsc_laserBeams (beam) % lensX                     = thsc_notSetReal
     thsc_laserBeams (beam) % lensY                     = thsc_notSetReal
     thsc_laserBeams (beam) % lensZ                     = thsc_notSetReal
     thsc_laserBeams (beam) % noEnergyDeposition        = .false.
     thsc_laserBeams (beam) % numberOfRays              = thsc_notSetInteger
     thsc_laserBeams (beam) % omega                     = thsc_notSetReal
     thsc_laserBeams (beam) % polarizationAngle         = thsc_notSetReal
     thsc_laserBeams (beam) % pulseNumber               = thsc_notSetInteger
     thsc_laserBeams (beam) % pulseStartingTime         = thsc_notSetReal
     thsc_laserBeams (beam) % pulseEndingTime           = thsc_notSetReal
     thsc_laserBeams (beam) % semiAxisMajorTorsionAngle = thsc_notSetReal
     thsc_laserBeams (beam) % semiAxisMajorTorsionAxis  = ' '
     thsc_laserBeams (beam) % semiAxisUnitMajorX        = thsc_notSetReal
     thsc_laserBeams (beam) % semiAxisUnitMajorY        = thsc_notSetReal
     thsc_laserBeams (beam) % semiAxisUnitMajorZ        = thsc_notSetReal
     thsc_laserBeams (beam) % semiAxisUnitMinorX        = thsc_notSetReal
     thsc_laserBeams (beam) % semiAxisUnitMinorY        = thsc_notSetReal
     thsc_laserBeams (beam) % semiAxisUnitMinorZ        = thsc_notSetReal
     thsc_laserBeams (beam) % target2LensMagnification  = thsc_notSetReal
     thsc_laserBeams (beam) % targetSemiAxisMajor       = thsc_notSetReal
     thsc_laserBeams (beam) % targetSemiAxisMinor       = thsc_notSetReal
     thsc_laserBeams (beam) % targetX                   = thsc_notSetReal
     thsc_laserBeams (beam) % targetY                   = thsc_notSetReal
     thsc_laserBeams (beam) % targetZ                   = thsc_notSetReal
     thsc_laserBeams (beam) % wavelength                = thsc_notSetReal

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_initializeLaserBeams
