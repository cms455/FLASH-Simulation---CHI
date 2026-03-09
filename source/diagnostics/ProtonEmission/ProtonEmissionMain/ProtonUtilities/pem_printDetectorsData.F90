!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_printDetectorsData
!!
!! NAME
!!
!!  pem_printDetectorsData
!!
!! SYNOPSIS
!!
!!  call pem_printDetectorsData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the generated data
!!  for all detectors to a text file. The information is written out to a file named
!!  <basenm>ProtonEmissionDetectors.txt, where <basenm> is the runtime parameter for
!!  output file names.
!!
!!***

subroutine pem_printDetectorsData ()

  use Driver_interface,    ONLY : Driver_abortFlash

  use ProtonEmission_data,  ONLY : pem_baseName,         &
                                   pem_detectors,        &
                                   pem_globalMe,         &
                                   pem_numberOfDetectors

  implicit none
   
#include "constants.h"
#include "ProtonEmission.h"
#include "Flash.h"

  character (len =  MAX_STRING_LENGTH) :: fileName
  character (len =  1                ) :: tiltAxis

  integer :: detector
  integer :: fileUnit
  integer :: ut_getFreeFileUnit

  real    :: centerX, centerY, centerZ
  real    :: maxDev
  real    :: nx, ny, nz
  real    :: pinholeDist, pinholeRadius
  real    :: pinholeX, pinholeY, pinholeZ
  real    :: sideLength
  real    :: tiltAngle
  real    :: uXx, uXy, uXz
  real    :: uYx, uYy, uYz

  real    :: comp (1:9)
!
!
!   ...Do the printout only on the master processor.
!
!
  if (pem_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Open the printout file.
!
!
  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (pem_baseName) // "ProtonEmissionDetectors.txt"

  open (fileUnit, file = fileName)
!
!
!     ...Loop over all detectors.
!
!
  do detector = 1, pem_numberOfDetectors

     uXx           = pem_detectors (detector) % axisXunitX
     uXy           = pem_detectors (detector) % axisXunitY
     uXz           = pem_detectors (detector) % axisXunitZ
     uYx           = pem_detectors (detector) % axisYunitX
     uYy           = pem_detectors (detector) % axisYunitY
     uYz           = pem_detectors (detector) % axisYunitZ
     centerX       = pem_detectors (detector) % centerX
     centerY       = pem_detectors (detector) % centerY
     centerZ       = pem_detectors (detector) % centerZ
     nx            = pem_detectors (detector) % normalX
     ny            = pem_detectors (detector) % normalY
     nz            = pem_detectors (detector) % normalZ
     pinholeDist   = pem_detectors (detector) % pinholeDist2Det
     pinholeRadius = pem_detectors (detector) % pinholeRadius
     pinholeX      = pem_detectors (detector) % pinholeX
     pinholeY      = pem_detectors (detector) % pinholeY
     pinholeZ      = pem_detectors (detector) % pinholeZ
     sideLength    = pem_detectors (detector) % sideLength
     tiltAngle     = pem_detectors (detector) % sideTiltingAngle
     tiltAxis      = pem_detectors (detector) % sideTiltingAxis

     write (fileUnit,'(/)'        )
     write (fileUnit,'(a,i2)'     ) "             PROTON EMISSION DETECTOR NR ",detector
     write (fileUnit,'(/)'        )

     write (fileUnit,'(a,es20.12)') " Detector center global x-coordinate            = ", centerX
     write (fileUnit,'(a,es20.12)') " Detector center global y-coordinate            = ", centerY
     write (fileUnit,'(a,es20.12)') " Detector center global z-coordinate            = ", centerZ
     write (fileUnit,'(a,es20.12)') " Detector square side length (cm)               = ", sideLength
     write (fileUnit,'(a,es20.12)') " Side tilting angle from tilting axis (degrees) = ", tiltAngle
     write (fileUnit,'(a,a1)'     ) " Global coordinate axis used for side tilting   = ", tiltAxis
     write (fileUnit,'(a,es20.12)') " Normal unit vector local x-coordinate          = ", nx
     write (fileUnit,'(a,es20.12)') " Normal unit vector local y-coordinate          = ", ny
     write (fileUnit,'(a,es20.12)') " Normal unit vector local z-coordinate          = ", nz
     write (fileUnit,'(a,es20.12)') " Axis X unit vector local x-coordinate          = ", uXx
     write (fileUnit,'(a,es20.12)') " Axis X unit vector local y-coordinate          = ", uXy
     write (fileUnit,'(a,es20.12)') " Axis X unit vector local z-coordinate          = ", uXz
     write (fileUnit,'(a,es20.12)') " Axis Y unit vector local x-coordinate          = ", uYx
     write (fileUnit,'(a,es20.12)') " Axis Y unit vector local y-coordinate          = ", uYy
     write (fileUnit,'(a,es20.12)') " Axis Y unit vector local z-coordinate          = ", uYz

     if (pinholeRadius > 0.0) then

     write (fileUnit,'(a,es20.12)') " Pinhole center global x-coordinate             = ", pinholeX
     write (fileUnit,'(a,es20.12)') " Pinhole center global y-coordinate             = ", pinholeY
     write (fileUnit,'(a,es20.12)') " Pinhole center global z-coordinate             = ", pinholeZ
     write (fileUnit,'(a,es20.12)') " Pinhole center distance to detector center     = ", pinholeDist
     write (fileUnit,'(a,es20.12)') " Pinhole radius (cm)                            = ", pinholeRadius

     end if
!
!
!     ...Print out maximum deviation from right hand rule vector triple (uX,uY,n).
!
!        We should have: uY x uX - n = 0 (3 components)
!                        uX x n - uY = 0 (3 components)
!                        uY x n + uX = 0 (3 components)
!
!        The absolute maximum deviation from 0 is recorded for all 9 components and printed.
!
!
     comp (1) = abs (uYy * uXz - uYz * uXy - nx)
     comp (2) = abs (uYz * uXx - uYx * uXz - ny)
     comp (3) = abs (uYx * uXy - uYy * uXx - nz)

     comp (4) = abs (uXy * nz - uXz * ny - uYx)
     comp (5) = abs (uXz * nx - uXx * nz - uYy)
     comp (6) = abs (uXx * ny - uXy * nx - uYz)

     comp (7) = abs (uYy * nz - uYz * ny + uXx)
     comp (8) = abs (uYz * nx - uYx * nz + uXy)
     comp (9) = abs (uYx * ny - uYy * nx + uXz)

     maxDev = maxval (comp (1:9))

     write (fileUnit,'(a,es20.12)') " Max dev of (uX,uY,n) from right hand rule      = ", maxDev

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
end subroutine pem_printDetectorsData
