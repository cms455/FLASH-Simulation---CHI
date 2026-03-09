!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LaserBeams/thsc_initializeBeams
!!
!! NAME
!!
!!  thsc_initializeBeams
!!
!! SYNOPSIS
!!
!!  call thsc_initializeBeams ()
!!
!! DESCRIPTION
!!
!!  Initializes the beams.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!***

subroutine thsc_initializeBeams ()

  use ThomsonScattering_data,   ONLY : thsc_beams,         &
                                   thsc_notSetInteger, &
                                   thsc_notSetReal,    &
                                   thsc_numberOfBeams
  implicit none

  integer :: beam
!
!
!     ...Do the initialization.
!
!
  do beam = 1, thsc_numberOfBeams

     thsc_beams (beam) % crossSectionFunctionType  = ' '
     thsc_beams (beam) % dimensionality            = thsc_notSetInteger
     thsc_beams (beam) % distanceLens2Target       = thsc_notSetReal
     thsc_beams (beam) % frequency                 = thsc_notSetReal
     thsc_beams (beam) % gaussianCenterMajor       = thsc_notSetReal
     thsc_beams (beam) % gaussianCenterMinor       = thsc_notSetReal
     thsc_beams (beam) % gaussianExponent          = thsc_notSetReal
     thsc_beams (beam) % gaussianRadiusMajor       = thsc_notSetReal
     thsc_beams (beam) % gaussianRadiusMinor       = thsc_notSetReal
     thsc_beams (beam) % gridDelta1stDim           = thsc_notSetReal
     thsc_beams (beam) % gridDelta2ndDim           = thsc_notSetReal
     thsc_beams (beam) % gridFirstTic1stDim        = thsc_notSetReal
     thsc_beams (beam) % gridFirstTic2ndDim        = thsc_notSetReal
     thsc_beams (beam) % gridnTics1stDim           = thsc_notSetInteger
     thsc_beams (beam) % gridnTics2ndDim           = thsc_notSetInteger
     thsc_beams (beam) % gridType                  = ' '
     thsc_beams (beam) % gridWeight                = thsc_notSetReal
     thsc_beams (beam) % lensSemiAxisMajor         = thsc_notSetReal
     thsc_beams (beam) % lensSemiAxisMinor         = thsc_notSetReal
     thsc_beams (beam) % lensX                     = thsc_notSetReal
     thsc_beams (beam) % lensY                     = thsc_notSetReal
     thsc_beams (beam) % lensZ                     = thsc_notSetReal
     thsc_beams (beam) % pulseNumber               = thsc_notSetInteger
     thsc_beams (beam) % pulseStartingTime         = thsc_notSetReal
     thsc_beams (beam) % pulseEndingTime           = thsc_notSetReal
     thsc_beams (beam) % powerMeasureDist1         = thsc_notSetReal
     thsc_beams (beam) % powerMeasureDist2         = thsc_notSetReal
     thsc_beams (beam) % pulseEndingTime           = thsc_notSetReal
     thsc_beams (beam) % semiAxisMajorTorsionAngle = thsc_notSetReal
     thsc_beams (beam) % semiAxisMajorTorsionAxis  = ' '
     thsc_beams (beam) % semiAxisUnitMajorX        = thsc_notSetReal
     thsc_beams (beam) % semiAxisUnitMajorY        = thsc_notSetReal
     thsc_beams (beam) % semiAxisUnitMajorZ        = thsc_notSetReal
     thsc_beams (beam) % semiAxisUnitMinorX        = thsc_notSetReal
     thsc_beams (beam) % semiAxisUnitMinorY        = thsc_notSetReal
     thsc_beams (beam) % semiAxisUnitMinorZ        = thsc_notSetReal
     thsc_beams (beam) % target2LensMagnification  = thsc_notSetReal
     thsc_beams (beam) % targetSemiAxisMajor       = thsc_notSetReal
     thsc_beams (beam) % targetSemiAxisMinor       = thsc_notSetReal
     thsc_beams (beam) % axisUnit1X                = thsc_notSetReal
     thsc_beams (beam) % axisUnit1Y                = thsc_notSetReal
     thsc_beams (beam) % axisUnit1Z                = thsc_notSetReal
     thsc_beams (beam) % axisUnit2X                = thsc_notSetReal
     thsc_beams (beam) % axisUnit2Y                = thsc_notSetReal
     thsc_beams (beam) % axisUnit2Z                = thsc_notSetReal
     thsc_beams (beam) % axisUnit3X                = thsc_notSetReal
     thsc_beams (beam) % axisUnit3Y                = thsc_notSetReal
     thsc_beams (beam) % axisUnit3Z                = thsc_notSetReal
     thsc_beams (beam) % detector                  = thsc_notSetInteger
     thsc_beams (beam) % targetX                   = thsc_notSetReal
     thsc_beams (beam) % targetY                   = thsc_notSetReal
     thsc_beams (beam) % targetZ                   = thsc_notSetReal
     thsc_beams (beam) % wavelength                = thsc_notSetReal
     thsc_beams (beam) % dphi                      = thsc_notSetReal
     thsc_beams (beam) % numberOfRays              = thsc_notSetInteger

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_initializeBeams
