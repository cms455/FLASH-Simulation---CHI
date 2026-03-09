!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LightDetection/thsc_setupDetectors
!!
!! NAME
!!
!!  thsc_setupDetectors
!!
!! SYNOPSIS
!!
!!  call thsc_setupDetectors ()
!!
!! DESCRIPTION
!!
!!  Sets up the detectors (location, properties) to be used for proton imaging.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!  All needed info is read in as runtime parameters.
!!
!!***

subroutine thsc_setupDetectors ()

  use Driver_interface,            ONLY : Driver_abortFlash

  use thsc_interface,              ONLY : thsc_detectorsCheck,      &
                                          thsc_initializeDetectors, &
                                          thsc_detectorsInfo
  
  use ThomsonScattering_data,      ONLY : thsc_beamsAreSetup,      &
                                          thsc_meshMe,             &
                                          thsc_detectorFilesID,    &
                                          thsc_computeSpectra,     &
                                          thsc_spectrumFilesID,    &
                                          thsc_beams,              &
                                          thsc_detectors,          &
                                          thsc_detectorsAreSetup,  &
                                          thsc_degrees2rad,        &
                                          thsc_gridGeometry,       &
                                          thsc_numberOfBeams,      &
                                          thsc_numberOfDetectors

  use Logfile_interface,           ONLY : Logfile_stampMessage

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none

#include "constants.h"

  character (len = MAX_STRING_LENGTH) :: parameterString

  integer :: detector
  integer :: npts, ibeam

  real    :: centerX, centerY, centerZ
  real    :: targetX, targetY, targetZ

  real    :: apertureAngle
  real    :: targetRadius
  real    :: dOmega
  real    :: lamsMin, lamsMax
  real    :: omgL
!
!
!     ...Allocate the detectors array.
!
!  
  allocate (thsc_detectors (1:thsc_numberOfDetectors))

  call thsc_initializeDetectors()
!
!
!     ...Read the detector runtime parameters.
!
!
  do detector = 1, thsc_numberOfDetectors

     write (parameterString,'(a,i0)') "thsc_detectorCenterX_", detector
     call RuntimeParameters_get (parameterString, centerX)

     write (parameterString,'(a,i0)') "thsc_detectorCenterY_", detector
     call RuntimeParameters_get (parameterString, centerY)

     write (parameterString,'(a,i0)') "thsc_detectorCenterZ_", detector
     call RuntimeParameters_get (parameterString, centerZ)

     write (parameterString,'(a,i0)') "thsc_detectorTargetX_", detector
     call RuntimeParameters_get (parameterString, targetX)

     write (parameterString,'(a,i0)') "thsc_detectorTargetY_", detector
     call RuntimeParameters_get (parameterString, targetY)

     write (parameterString,'(a,i0)') "thsc_detectorTargetZ_", detector
     call RuntimeParameters_get (parameterString, targetZ)

     write (parameterString,'(a,i0)') "thsc_detectorTargetRadius_", detector
     call RuntimeParameters_get (parameterString, targetRadius)

     write (parameterString,'(a,i0)') "thsc_detectorApertureAngle_", detector
     call RuntimeParameters_get (parameterString, apertureAngle)

     write (parameterString,'(a,i0)') "thsc_dOmegaOfDetector_", detector
     call RuntimeParameters_get (parameterString, dOmega)

     write (parameterString,'(a,i0)') "thsc_spectrumLamsMin_", detector
     call RuntimeParameters_get (parameterString, lamsMin)

     write (parameterString,'(a,i0)') "thsc_spectrumLamsMax_", detector
     call RuntimeParameters_get (parameterString, lamsMax)

     write (parameterString,'(a,i0)') "thsc_spectrumNpts_", detector
     call RuntimeParameters_get (parameterString, npts)
!
!
!     ...Catch any bad data at this point.
!
!  

     if (apertureAngle < 0.0 .or. apertureAngle >= 180.0) then
        if (targetRadius .LE. 0.0) then
           write (*,*) ' Detector # , aperture angle = ',detector, apertureAngle
           call Driver_abortFlash ("thsc_setupDetectors: Aperture angle must be between 0 and < 180 deg!")
        end if
     end if
!
!
!     ...Perform some unit conversions.
!
!
     apertureAngle = apertureAngle * thsc_degrees2rad        ! convert to radians

!
!
!     ...Store detector data obtained so far into appropriate places.
!
!  
     thsc_detectors (detector) % centerX                   = centerX                      ! in cm
     thsc_detectors (detector) % centerY                   = centerY                      ! in cm
     thsc_detectors (detector) % centerZ                   = centerZ                      ! in cm
     thsc_detectors (detector) % targetX                   = targetX                      ! in cm
     thsc_detectors (detector) % targetY                   = targetY                      ! in cm
     thsc_detectors (detector) % targetZ                   = targetZ                      ! in cm
     thsc_detectors (detector) % targetRadius              = targetRadius                 ! in cm
     thsc_detectors (detector) % apertureAngle             = apertureAngle                ! in radians
     thsc_detectors (detector) % dOmega                    = dOmega                       ! in sr

     thsc_detectors (detector) % gamma                     = 0.5 * PI
     thsc_detectors (detector) % udrift                    = 0.0 ! was for debugging: thsc_meshMe

     if (thsc_beamsAreSetup) then
        do ibeam = 1, thsc_numberOfBeams
           if (thsc_beams (ibeam) % detector == detector) then
              omgL = 2.0*PI*thsc_beams(ibeam) % frequency
              thsc_detectors (detector) % omgL = omgL
#ifdef DEBUG_THOMSONSCATTERING
              if (thsc_meshMe==MASTER_PE) &
                   print*,'Set thsc_detectors (',detector,') % omgL from beam',ibeam,' to',omgL
#endif
              exit
           end if
        end do
     end if

     if (thsc_computeSpectra) then
        thsc_detectors (detector) % LamsMin                   = lamsMin
        thsc_detectors (detector) % LamsMax                   = lamsMax
        thsc_detectors (detector) % npts                      = npts
        allocate( thsc_detectors (detector) % omgs (1:npts) )
     end if

  enddo
!
!
!     ...Extract more detector info (if needed) and check the gathered detectors data.
!
!  
  call thsc_detectorsInfo  ()
  call thsc_detectorsCheck ()
!
!
!   ...Allocate file ID array for further reference.
!
!
  allocate (thsc_detectorFilesID (1:thsc_numberOfDetectors))
  allocate (thsc_spectrumFilesID (1:thsc_numberOfDetectors))
  thsc_detectorFilesID (1:thsc_numberOfDetectors) = -998
  thsc_spectrumFilesID (1:thsc_numberOfDetectors) = -999
!
!
!     ...Set detectors status indicator.
!
!
  thsc_detectorsAreSetup = .true.
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_setupDetectors
