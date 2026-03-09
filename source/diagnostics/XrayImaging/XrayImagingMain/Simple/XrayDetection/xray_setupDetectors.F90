!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayDetection/xray_setupDetectors
!!
!! NAME
!!
!!  xray_setupDetectors
!!
!! SYNOPSIS
!!
!!  call xray_setupDetectors ()
!!
!! DESCRIPTION
!!
!!  Sets up the detectors (location, properties) to be used for X-ray imaging.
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

subroutine xray_setupDetectors ()

  use Driver_interface,            ONLY : Driver_abortFlash

  use xray_interface,              ONLY : xray_detectorsInfo
  
  use XrayImaging_data,            ONLY : xray_detectorFilesID,    &
                                          xray_detectors,          &
                                          xray_detectorsAreSetup,  &
                                          xray_degrees2rad,        &
                                          xray_gridGeometry,       &
                                          xray_microns2cm,         &
                                          xray_numberOfDetectors

  use Logfile_interface,           ONLY : Logfile_stampMessage

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none

#include "XrayImaging.h"
#include "Flash.h"
#include "constants.h"

  character (len = MAX_STRING_LENGTH) :: parameterString
  character (len = 1)                 :: sideTiltingAxis

  logical :: alignWRTorigin
  logical :: perpendicularXrays

  integer :: detector
  integer :: energyLevelCount
  integer :: level
  integer :: resolution

  real    :: centerX, centerY, centerZ
  real    :: energyLevel, energyFraction
  real    :: normalX, normalY, normalZ
  real    :: originX, originY, originZ
  real    :: sideLength
  real    :: sideTiltingAngle
  real    :: time2record
  real    :: totalFraction
!
!
!     ...Allocate the detectors array.
!
!  
  allocate (xray_detectors (1:xray_numberOfDetectors))
!
!
!     ...Read the detector runtime parameters.
!
!
  do detector = 1, xray_numberOfDetectors

     write (parameterString,'(a,i0)') "xray_detectorAlignWRTorigin_", detector
     call RuntimeParameters_get (parameterString, alignWRTorigin)

     write (parameterString,'(a,i0)') "xray_detectorCenterX_", detector
     call RuntimeParameters_get (parameterString, centerX)

     write (parameterString,'(a,i0)') "xray_detectorCenterY_", detector
     call RuntimeParameters_get (parameterString, centerY)

     write (parameterString,'(a,i0)') "xray_detectorCenterZ_", detector
     call RuntimeParameters_get (parameterString, centerZ)

     write (parameterString,'(a,i0)') "xray_detectorEnergyLevelCount_", detector
     call RuntimeParameters_get (parameterString, energyLevelCount)

     write (parameterString,'(a,i0)') "xray_detectorNormalX_", detector
     call RuntimeParameters_get (parameterString, normalX)

     write (parameterString,'(a,i0)') "xray_detectorNormalY_", detector
     call RuntimeParameters_get (parameterString, normalY)

     write (parameterString,'(a,i0)') "xray_detectorNormalZ_", detector
     call RuntimeParameters_get (parameterString, normalZ)

     write (parameterString,'(a,i0)') "xray_detectorOriginX_", detector
     call RuntimeParameters_get (parameterString, originX)

     write (parameterString,'(a,i0)') "xray_detectorOriginY_", detector
     call RuntimeParameters_get (parameterString, originY)

     write (parameterString,'(a,i0)') "xray_detectorOriginZ_", detector
     call RuntimeParameters_get (parameterString, originZ)

     write (parameterString,'(a,i0)') "xray_detectorPerpXrays_", detector
     call RuntimeParameters_get (parameterString, perpendicularXrays)

     write (parameterString,'(a,i0)') "xray_detectorResolution_", detector
     call RuntimeParameters_get (parameterString, resolution)

     write (parameterString,'(a,i0)') "xray_detectorSideLength_", detector
     call RuntimeParameters_get (parameterString, sideLength)

     write (parameterString,'(a,i0)') "xray_detectorSideTiltingAngle_", detector
     call RuntimeParameters_get (parameterString, sideTiltingAngle)

     write (parameterString,'(a,i0)') "xray_detectorSideTiltingAxis_", detector
     call RuntimeParameters_get (parameterString, sideTiltingAxis)

     write (parameterString,'(a,i0)') "xray_detectorTime2Record_", detector
     call RuntimeParameters_get (parameterString, time2record)
!
!
!     ...Catch any bad data at this point.
!
!  
     if (energyLevelCount < 1) then
         write (*,*) ' Detector # , energy level count = ',detector, energyLevelCount
         call Driver_abortFlash ("xray_setupDetectors: The energy level count must be > 0!")
     end if

     if (energyLevelCount > XRAY_MAXENERGYLEVELS) then
         write (*,*) ' Detector # , energy level count = ',detector, energyLevelCount
         call Driver_abortFlash ("xray_setupDetectors: The energy level count must be <= XRAY_MAXENERGYLEVELS!")
     end if

     if (resolution < 1) then
         write (*,*) ' Detector # , resolution = ',detector, resolution
         call Driver_abortFlash ("xray_setupDetectors: The resolution must be > 0!")
     end if

     if (sideLength <= 0.0) then
         write (*,*) ' Detector # , side length = ',detector, sideLength
         call Driver_abortFlash ("xray_setupDetectors: The side of the detector screen must be > 0!")
     end if

     if (sideTiltingAngle < 0.0) then
         write (*,*) ' Detector # , side tilting angle = ',detector, sideTiltingAngle
         call Driver_abortFlash ("xray_setupDetectors: The tilting angle of a side must be >= 0 degrees!")
     end if

     if (sideTiltingAngle >= 90.0) then
         write (*,*) ' Detector # , side tilting angle = ',detector, sideTiltingAngle
         call Driver_abortFlash ("xray_setupDetectors: The tilting angle of a side must be < 90 degrees!")
     end if

     if (      (sideTiltingAxis /= 'x') &
         .and. (sideTiltingAxis /= 'y') &
         .and. (sideTiltingAxis /= 'z') ) then
          write (*,*) ' Detector # , side tilting axis = ',detector, sideTiltingAxis
          call Driver_abortFlash ("xray_setupDetectors: invalid side tilting axis!")
     end if
!
!
!     ...Perform some unit conversions.
!
!
     sideTiltingAngle = sideTiltingAngle * xray_degrees2rad        ! convert to radians
!
!
!     ...Store detector data obtained so far into appropriate places.
!
!  
     xray_detectors (detector) % alignWRTorigin            = alignWRTorigin
     xray_detectors (detector) % centerX                   = centerX                      ! in cm
     xray_detectors (detector) % centerY                   = centerY                      ! in cm
     xray_detectors (detector) % centerZ                   = centerZ                      ! in cm
     xray_detectors (detector) % energyLevelCount          = energyLevelCount             !
     xray_detectors (detector) % normalX                   = normalX                      ! in cm
     xray_detectors (detector) % normalY                   = normalY                      ! in cm
     xray_detectors (detector) % normalZ                   = normalZ                      ! in cm
     xray_detectors (detector) % originX                   = originX                      ! in cm
     xray_detectors (detector) % originY                   = originY                      ! in cm
     xray_detectors (detector) % originZ                   = originZ                      ! in cm
     xray_detectors (detector) % perpendicularXrays        = perpendicularXrays
     xray_detectors (detector) % resolution                = resolution
     xray_detectors (detector) % sideLength                = sideLength                   ! in cm
     xray_detectors (detector) % sideTiltingAngle          = sideTiltingAngle             ! in rad
     xray_detectors (detector) % sideTiltingAxis           = sideTiltingAxis
     xray_detectors (detector) % time2record               = time2record                  ! in sec
!
!
!     ...Read in the individual energy levels and their fractions.
!
!  
     totalFraction = 0.0

     do level = 1, energyLevelCount

        write (parameterString,'(a,i0,a,i0)') "xray_detectorEnergy_", detector, "_Level_", level
        call RuntimeParameters_get (parameterString, energyLevel)
        write (parameterString,'(a,i0,a,i0)') "xray_detectorEnergy_", detector, "_Fraction_", level
        call RuntimeParameters_get (parameterString, energyFraction)

        if (energyLevel < 10.0) then
            write (*,*) ' Detector # , enery level, X-ray energy = ',detector, level, energyLevel
            call Driver_abortFlash ("xray_setupDetectors: The X-ray energy must be >= 10 eV!")
        end if

        if (energyLevel > 1.0e+06) then
            write (*,*) ' Detector # , enery level, X-ray energy = ',detector, level, energyLevel
            call Driver_abortFlash ("xray_setupDetectors: The X-ray energy must be < 1 MeV!")
        end if

        if (energyFraction < 0.0 .or. energyFraction > 1.0) then
            write (*,*) ' Detector # , enery level, Energy fraction = ',detector, level, energyFraction
            call Driver_abortFlash ("xray_setupDetectors: The energy fraction must be bound by [0,1]!")
        end if

        totalFraction = totalFraction + energyFraction

        xray_detectors (detector) % energyLevels    (level)  = energyLevel             ! in eV
        xray_detectors (detector) % energyFractions (level)  = energyFraction          !

     end do

     if (totalFraction /= 1.0) then
         write (*,*) ' Detector # , Total energy fraction = ',detector, totalFraction
         call Driver_abortFlash ("xray_setupDetectors: The total energy fraction must be = 1!")
     end if

  enddo
!
!
!     ...Extract more detector info (if needed).
!
!  
  call xray_detectorsInfo  ()
!
!
!   ...Allocate file ID array for further reference.
!
!
  allocate (xray_detectorFilesID (1:xray_numberOfDetectors))
!
!
!     ...Set detectors status indicator.
!
!
  xray_detectorsAreSetup = .true.
!
!
!     ...Ready!
!
!
  return
end subroutine xray_setupDetectors
