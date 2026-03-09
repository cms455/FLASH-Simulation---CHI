!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonDetection/pem_setupDetectors
!!
!! NAME
!!
!!  pem_setupDetectors
!!
!! SYNOPSIS
!!
!!  call pem_setupDetectors ()
!!
!! DESCRIPTION
!!
!!  Sets up the detectors (location, properties) to be used for proton emission.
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

subroutine pem_setupDetectors ()

  use Driver_interface,            ONLY : Driver_abortFlash

  use pem_interface,               ONLY : pem_detectorsCheck, &
                                          pem_detectorsInfo
  
  use ProtonEmission_data,         ONLY : pem_baseName,           &
                                          pem_detectorFileNames,  &
                                          pem_detectorFileUnits,  &
                                          pem_detectors,          &
                                          pem_detectorsAreSetup,  &
                                          pem_degrees2rad,        &
                                          pem_gridGeometry,       &
                                          pem_initDetectorFiles,  &
                                          pem_microns2cm,         &
                                          pem_numberOfDetectors

  use Logfile_interface,           ONLY : Logfile_stampMessage

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none

#include "ProtonEmission.h"
#include "Flash.h"
#include "constants.h"

  character (len = 2                ) :: charDetectorID
  character (len = MAX_STRING_LENGTH) :: fileName
  character (len = MAX_STRING_LENGTH) :: parameterString
  character (len = 1)                 :: sideTiltingAxis

  integer :: detector

  real    :: centerX, centerY, centerZ
  real    :: normalX, normalY, normalZ
  real    :: pinholeDist2Det, pinholeRadius
  real    :: sideLength
  real    :: sideTiltingAngle
!
!
!     ...Allocate all arrays associated with the detectors.
!
!  
  allocate (pem_detectors         (1:pem_numberOfDetectors))
  allocate (pem_detectorFileUnits (1:pem_numberOfDetectors))
  allocate (pem_detectorFileNames (1:pem_numberOfDetectors))
!
!
!     ...Read the detector runtime parameters.
!
!
  do detector = 1, pem_numberOfDetectors

     write (parameterString,'(a,i0)') "pem_detectorCenterX_", detector
     call RuntimeParameters_get (parameterString, centerX)

     write (parameterString,'(a,i0)') "pem_detectorCenterY_", detector
     call RuntimeParameters_get (parameterString, centerY)

     write (parameterString,'(a,i0)') "pem_detectorCenterZ_", detector
     call RuntimeParameters_get (parameterString, centerZ)

     write (parameterString,'(a,i0)') "pem_detectorNormalX_", detector
     call RuntimeParameters_get (parameterString, normalX)

     write (parameterString,'(a,i0)') "pem_detectorNormalY_", detector
     call RuntimeParameters_get (parameterString, normalY)

     write (parameterString,'(a,i0)') "pem_detectorNormalZ_", detector
     call RuntimeParameters_get (parameterString, normalZ)

     write (parameterString,'(a,i0)') "pem_detectorPinholeDist2Det_", detector
     call RuntimeParameters_get (parameterString, pinholeDist2Det)

     write (parameterString,'(a,i0)') "pem_detectorPinholeRadius_", detector
     call RuntimeParameters_get (parameterString, pinholeRadius)

     write (parameterString,'(a,i0)') "pem_detectorSideLength_", detector
     call RuntimeParameters_get (parameterString, sideLength)

     write (parameterString,'(a,i0)') "pem_detectorSideTiltingAngle_", detector
     call RuntimeParameters_get (parameterString, sideTiltingAngle)

     write (parameterString,'(a,i0)') "pem_detectorSideTiltingAxis_", detector
     call RuntimeParameters_get (parameterString, sideTiltingAxis)
!
!
!     ...Catch obvious blunders at this point.
!
!  
     if (pinholeRadius > 0.0 .and. pinholeDist2Det < 0.0) then
         write (*,*) ' Detector # , pinhole radius            = ',detector, pinholeRadius
         write (*,*) ' Detector # , pinhole detector distance = ',detector, pinholeDist2Det
         call Driver_abortFlash ("pem_setupDetectors: Pinhole specified, but no distance from detector!")
     end if

     if (pinholeDist2Det > 0.0 .and. pinholeRadius < 0.0) then
         write (*,*) ' Detector # , pinhole radius            = ',detector, pinholeRadius
         write (*,*) ' Detector # , pinhole detector distance = ',detector, pinholeDist2Det
         call Driver_abortFlash ("pem_setupDetectors: No pinhole size, but distance to detector given!")
     end if

     if (sideLength <= 0.0) then
         write (*,*) ' Detector # , side length = ',detector, sideLength
         call Driver_abortFlash ("pem_setupDetectors: The side of the detector screen must be > 0!")
     end if

     if (sideTiltingAngle < 0.0) then
         write (*,*) ' Detector # , side tilting angle = ',detector, sideTiltingAngle
         call Driver_abortFlash ("pem_setupDetectors: The tilting angle of a side must be >= 0 degrees!")
     end if

     if (sideTiltingAngle >= 90.0) then
         write (*,*) ' Detector # , side tilting angle = ',detector, sideTiltingAngle
         call Driver_abortFlash ("pem_setupDetectors: The tilting angle of a side must be < 90 degrees!")
     end if

     if (      (sideTiltingAxis /= 'x') &
         .and. (sideTiltingAxis /= 'y') &
         .and. (sideTiltingAxis /= 'z') ) then
          write (*,*) ' Detector # , side tilting axis = ',detector, sideTiltingAxis
          call Driver_abortFlash ("ed_setupDetectors: invalid side tilting axis!")
     end if
!
!
!     ...Perform some unit conversions.
!
!
     sideTiltingAngle = sideTiltingAngle * pem_degrees2rad        ! convert to radians
!
!
!     ...Store detector data obtained so far into appropriate places.
!
!  
     pem_detectors (detector) % centerX                   = centerX                      ! in cm
     pem_detectors (detector) % centerY                   = centerY                      ! in cm
     pem_detectors (detector) % centerZ                   = centerZ                      ! in cm
     pem_detectors (detector) % normalX                   = normalX                      ! in cm
     pem_detectors (detector) % normalY                   = normalY                      ! in cm
     pem_detectors (detector) % normalZ                   = normalZ                      ! in cm
     pem_detectors (detector) % pinholeDist2Det           = pinholeDist2Det              ! in cm
     pem_detectors (detector) % pinholeRadius             = pinholeRadius                ! in cm
     pem_detectors (detector) % protonCount               = 0.0                          ! in protons
     pem_detectors (detector) % sideLength                = sideLength                   ! in cm
     pem_detectors (detector) % sideTiltingAngle          = sideTiltingAngle             ! in rad
     pem_detectors (detector) % sideTiltingAxis           = sideTiltingAxis

  enddo
!
!
!     ...Extract more detector info (if needed) and check the gathered detectors data.
!
!  
  call pem_detectorsInfo  ()
  call pem_detectorsCheck ()
!
!
!   ...Construct all detector file(s) names.
!
!
  do detector = 1, pem_numberOfDetectors

     if (detector > 99) then
         call Driver_abortFlash ("pem_setupDetectors: Number of detectors must be < 100!")
     end if

     write (charDetectorID,'(I2.2)') detector
     fileName = trim (pem_baseName) // "EmissionProtonDetector" // charDetectorID
     fileName = trim (fileName)
     pem_detectorFileNames (detector) = fileName

  end do
!
!
!   ...Indicate the wish to start using the detector file(s). This keyword controls the
!      actions to be done on the detector file(s) when first opening them (like writing
!      headers, status for opening, etc...).
!
!
  pem_initDetectorFiles = .true.
!
!
!     ...Set detectors status indicator.
!
!
  pem_detectorsAreSetup = .true.
!
!
!     ...Ready!
!
!
  return
end subroutine pem_setupDetectors
