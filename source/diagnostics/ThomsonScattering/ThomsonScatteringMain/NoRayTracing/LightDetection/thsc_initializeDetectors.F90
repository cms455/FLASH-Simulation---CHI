!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LightDetection/thsc_initializeDetectors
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
!!  none
!!
!! NOTES
!!
!!***

subroutine thsc_initializeDetectors ()

  use ThomsonScattering_data,   ONLY : thsc_detectors,        &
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

     thsc_detectors (detector) % axisUnit3X                = thsc_notSetReal
     thsc_detectors (detector) % axisUnit3Y                = thsc_notSetReal
     thsc_detectors (detector) % axisUnit3Z                = thsc_notSetReal
     thsc_detectors (detector) % centerX                   = thsc_notSetReal
     thsc_detectors (detector) % centerY                   = thsc_notSetReal
     thsc_detectors (detector) % centerZ                   = thsc_notSetReal
     thsc_detectors (detector) % distance2Target           = thsc_notSetReal
     thsc_detectors (detector) % targetX                   = thsc_notSetReal
     thsc_detectors (detector) % targetY                   = thsc_notSetReal
     thsc_detectors (detector) % targetZ                   = thsc_notSetReal
     thsc_detectors (detector) % targetRadius              = thsc_notSetReal
     thsc_detectors (detector) % apertureAngle             = thsc_notSetReal
     thsc_detectors (detector) % dOmega                    = thsc_notSetReal
     thsc_detectors (detector) % gamma                     = thsc_notSetReal
     thsc_detectors (detector) % udrift                    = thsc_notSetReal
     thsc_detectors (detector) % omgL                      = thsc_notSetReal
     thsc_detectors (detector) % LamsMin                   = thsc_notSetReal
     thsc_detectors (detector) % LamsMax                   = thsc_notSetReal
     thsc_detectors (detector) % omgsMin                   = thsc_notSetReal
     thsc_detectors (detector) % omgsMax                   = thsc_notSetReal
     thsc_detectors (detector) % dphi                      = thsc_notSetInteger
     thsc_detectors (detector) % omgs                      => NULL()

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_initializeDetectors
