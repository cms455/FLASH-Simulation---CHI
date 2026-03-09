!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/ScatteringUtilities/thsc_printDetectorsData
!!
!! NAME
!!
!!  thsc_printDetectorsData
!!
!! SYNOPSIS
!!
!!  call thsc_printDetectorsData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the generated data
!!  for all detectors to a text file. The information is written out to a file named
!!  <basenm>ThomsonDetectorsPrint.txt, where <basenm> is the runtime parameter for
!!  output file names.
!!
!!***

subroutine thsc_printDetectorsData ()

  use Driver_interface,    ONLY : Driver_abortFlash

  use ThomsonScattering_data,  ONLY : thsc_baseName,         &
                                  thsc_detectors,        &
                                  thsc_globalMe,         &
                                  thsc_numberOfDetectors

  implicit none
   
#include "constants.h"
#include "ThomsonScattering.h"
#include "Flash.h"

  character (len =  MAX_STRING_LENGTH) :: fileName

  integer :: detector
  integer :: fileUnit
  integer :: ut_getFreeFileUnit

  real    :: centerX, centerY, centerZ
  real    :: distD2T
  real    :: targetRadius, apertureAngle
  real    :: tx, ty, tz
  real    :: ux, uy, uz


!
!   ...Do the printout only on the master processor.
!
!
  if (thsc_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Open the printout file.
!
!
  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (thsc_baseName) // "ThomsonDetectorsPrint.txt"

  open (fileUnit, file = fileName)
!
!
!     ...Loop over all detectors.
!
!
  do detector = 1, thsc_numberOfDetectors

     ux         = thsc_detectors (detector) % axisUnit3X
     uy         = thsc_detectors (detector) % axisUnit3Y
     uz         = thsc_detectors (detector) % axisUnit3Z
     centerX     = thsc_detectors (detector) % centerX
     centerY     = thsc_detectors (detector) % centerY
     centerZ     = thsc_detectors (detector) % centerZ
     distD2T     = thsc_detectors (detector) % distance2Target
     apertureAngle       = thsc_detectors (detector) % apertureAngle
     targetRadius        = thsc_detectors (detector) % targetRadius
     tx          = thsc_detectors (detector) % targetX
     ty          = thsc_detectors (detector) % targetY
     tz          = thsc_detectors (detector) % targetZ

     write (fileUnit,'(/)'        )
     write (fileUnit,'(a,i2)'     ) "         SCATTERED LIGHT DETECTOR NR ",detector
     write (fileUnit,'(/)'        )

     write (fileUnit,'(a,es20.12)') " Center global x-coordinate                     = ", centerX
     write (fileUnit,'(a,es20.12)') " Center global y-coordinate                     = ", centerY
     write (fileUnit,'(a,es20.12)') " Center global z-coordinate                     = ", centerZ
     write (fileUnit,'(a,es20.12)') " Target location x-coordinate           = ", tx
     write (fileUnit,'(a,es20.12)') " Target location y-coordinate           = ", ty
     write (fileUnit,'(a,es20.12)') " Target location z-coordinate           = ", tz
     write (fileUnit,'(a,es20.12)') " Axis unit vector x-coordinate          = ", ux
     write (fileUnit,'(a,es20.12)') " Axis unit vector y-coordinate          = ", uy
     write (fileUnit,'(a,es20.12)') " Axis unit vector z-coordinate          = ", uz
     write (fileUnit,'(a,es20.12)') " Distance detector --> target center            = ", distD2T
     write (fileUnit,'(a,es20.12)') " Target radius                          = ", targetRadius
     write (fileUnit,'(a,es20.12)') " Detector aperture angle (rad)          = ", apertureAngle
     write (fileUnit,'(a, G20.12)') " npts              = ", thsc_detectors(detector) % npts
     write (fileUnit,'(a,en21.12)') " omgL              =" , thsc_detectors(detector) % omgL
     write (fileUnit,'(a,en21.12)') " omgsMin           =" , thsc_detectors(detector) % omgsMin
     write (fileUnit,'(a,en21.12)') " omgsMax           =" , thsc_detectors(detector) % omgsMax
     write (fileUnit,'(a,es20.12)') " LamsMin           = ", thsc_detectors(detector) % LamsMin
     write (fileUnit,'(a,es20.12)') " LamsMax           = ", thsc_detectors(detector) % LamsMax
     write (fileUnit,'(a, G20.12)') " associated(omgs)  = ", associated(thsc_detectors(detector) % omgs)

  end do
!
!
!   ...Close the printout file.
!
!
  close (fileUnit)
!
!
!    ...Ready!
!
!  
  return
end subroutine thsc_printDetectorsData
