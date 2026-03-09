!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Detectors/thsc_initializeDetectors
!!
!! NAME
!!
!!  thsc_initializeDetectors
!!
!! SYNOPSIS
!!
!!  call thsc_initializeDetectors ()
!!
!! DESCRIPTION
!!
!!  Initializes the detectors.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine thsc_initializeDetectors ()

  use ThomsonScattering_data,  ONLY : thsc_detectors,    &
                                      thsc_notSetInteger,    &
                                      thsc_notSetReal,       &
                                      thsc_numberOfDetectors
  implicit none

  integer :: detector
!
!
!     ...Do the initialization.
!
!
  do detector = 1, thsc_numberOfDetectors

     thsc_detectors (detector) % dimensionality            =  thsc_notSetInteger
     thsc_detectors (detector) % distanceLens2Target       =  thsc_notSetReal
     thsc_detectors (detector) % gridSeed                  =  thsc_notSetInteger
     thsc_detectors (detector) % laserBeam                 =  thsc_notSetInteger
     thsc_detectors (detector) % lensSemiAxisMajor         =  thsc_notSetReal
     thsc_detectors (detector) % lensSemiAxisMinor         =  thsc_notSetReal
     thsc_detectors (detector) % lensX                     =  thsc_notSetReal
     thsc_detectors (detector) % lensY                     =  thsc_notSetReal
     thsc_detectors (detector) % lensZ                     =  thsc_notSetReal
     thsc_detectors (detector) % noRayDeflection           =  .false.
     thsc_detectors (detector) % noRayPowerLoss            =  .false.
     thsc_detectors (detector) % numberOfRays              =  thsc_notSetInteger
     thsc_detectors (detector) % numberOfSpecPoints        =  thsc_notSetInteger
     thsc_detectors (detector) % omegas                    => NULL ()
     thsc_detectors (detector) % scatteredPower            => NULL ()
     thsc_detectors (detector) % screenWavelengths         =  .false.
     thsc_detectors (detector) % semiAxisMajorTorsionAngle =  thsc_notSetReal
     thsc_detectors (detector) % semiAxisMajorTorsionAxis  =  ' '
     thsc_detectors (detector) % semiAxisUnitMajorX        =  thsc_notSetReal
     thsc_detectors (detector) % semiAxisUnitMajorY        =  thsc_notSetReal
     thsc_detectors (detector) % semiAxisUnitMajorZ        =  thsc_notSetReal
     thsc_detectors (detector) % semiAxisUnitMinorX        =  thsc_notSetReal
     thsc_detectors (detector) % semiAxisUnitMinorY        =  thsc_notSetReal
     thsc_detectors (detector) % semiAxisUnitMinorZ        =  thsc_notSetReal
     thsc_detectors (detector) % skipTimeResolve           =  .false.
     thsc_detectors (detector) % target2LensMagnification  =  thsc_notSetReal
     thsc_detectors (detector) % targetSemiAxisMajor       =  thsc_notSetReal
     thsc_detectors (detector) % targetSemiAxisMinor       =  thsc_notSetReal
     thsc_detectors (detector) % targetX                   =  thsc_notSetReal
     thsc_detectors (detector) % targetY                   =  thsc_notSetReal
     thsc_detectors (detector) % targetZ                   =  thsc_notSetReal
     thsc_detectors (detector) % wavelengthMin             =  thsc_notSetReal
     thsc_detectors (detector) % wavelengthMax             =  thsc_notSetReal
     thsc_detectors (detector) % wavelengths               => NULL ()

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_initializeDetectors
