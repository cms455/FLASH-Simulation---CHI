!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayUtilities/xray_printDetectorsData
!!
!! NAME
!!
!!  xray_printDetectorsData
!!
!! SYNOPSIS
!!
!!  call xray_printDetectorsData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the generated data
!!  for all detectors to a text file. The information is written out to a file named
!!  <basenm>XrayImagingDetectors.txt, where <basenm> is the runtime parameter for
!!  output file names.
!!
!!***

subroutine xray_printDetectorsData ()

  use Driver_interface,  ONLY : Driver_abortFlash

  use XrayImaging_data,  ONLY : xray_baseName,         &
                                xray_detectors,        &
                                xray_globalMe,         &
                                xray_numberOfDetectors

  implicit none
   
#include "constants.h"
#include "XrayImaging.h"
#include "Flash.h"

  character (len =  MAX_STRING_LENGTH) :: fileName
  character (len =  1                ) :: tiltAxis
  character (len =  20               ) :: energyFormat

  logical :: alignWRTorigin
  logical :: perpXrays

  integer :: detector
  integer :: energyLevels
  integer :: fileUnit
  integer :: level
  integer :: resolution
  integer :: ut_getFreeFileUnit

  real    :: centerX, centerY, centerZ
  real    :: cLLx, cLLy, cLLz
  real    :: cLRx, cLRy, cLRz
  real    :: cULx, cULy, cULz
  real    :: cURx, cURy, cURz
  real    :: dist2DC, dist2XO
  real    :: distLL2LR, distLR2UR, distUR2UL, distUL2LL
  real    :: energy
  real    :: fraction
  real    :: maxDev
  real    :: nx, ny, nz
  real    :: originX, originY, originZ
  real    :: pixelIaxisX, pixelIaxisY, pixelIaxisZ
  real    :: pixelJaxisX, pixelJaxisY, pixelJaxisZ
  real    :: pixelWidth
  real    :: sideLength
  real    :: tiltAngle
  real    :: time2record
  real    :: uIx, uIy, uIz
  real    :: uJx, uJy, uJz

  real    :: comp (1:9)
!
!
!   ...Do the printout only on the master processor.
!
!
  if (xray_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Open the printout file.
!
!
  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (xray_baseName) // "XrayImagingDetectors.txt"

  open (fileUnit, file = fileName)
!
!
!     ...Loop over all detectors.
!
!
  energyFormat = '(a,es20.12,a,f5.3,a)'

  do detector = 1, xray_numberOfDetectors

     alignWRTorigin = xray_detectors (detector) % alignWRTorigin
     centerX        = xray_detectors (detector) % centerX
     centerY        = xray_detectors (detector) % centerY
     centerZ        = xray_detectors (detector) % centerZ
     cLLx           = xray_detectors (detector) % cornerLowerLeftX
     cLLy           = xray_detectors (detector) % cornerLowerLeftY
     cLLz           = xray_detectors (detector) % cornerLowerLeftZ
     cLRx           = xray_detectors (detector) % cornerLowerRightX
     cLRy           = xray_detectors (detector) % cornerLowerRightY
     cLRz           = xray_detectors (detector) % cornerLowerRightZ
     cULx           = xray_detectors (detector) % cornerUpperLeftX
     cULy           = xray_detectors (detector) % cornerUpperLeftY
     cULz           = xray_detectors (detector) % cornerUpperLeftZ
     cURx           = xray_detectors (detector) % cornerUpperRightX
     cURy           = xray_detectors (detector) % cornerUpperRightY
     cURz           = xray_detectors (detector) % cornerUpperRightZ
     dist2DC        = xray_detectors (detector) % distance2Domain3DCenter
     dist2XO        = xray_detectors (detector) % distance2XrayOrigin
     energyLevels   = xray_detectors (detector) % energyLevelCount
     nx             = xray_detectors (detector) % normalX
     ny             = xray_detectors (detector) % normalY
     nz             = xray_detectors (detector) % normalZ
     originX        = xray_detectors (detector) % originX
     originY        = xray_detectors (detector) % originY
     originZ        = xray_detectors (detector) % originZ
     perpXrays      = xray_detectors (detector) % perpendicularXrays
     pixelIaxisX    = xray_detectors (detector) % pixelIaxisX
     pixelIaxisY    = xray_detectors (detector) % pixelIaxisY
     pixelIaxisZ    = xray_detectors (detector) % pixelIaxisZ
     pixelJaxisX    = xray_detectors (detector) % pixelJaxisX
     pixelJaxisY    = xray_detectors (detector) % pixelJaxisY
     pixelJaxisZ    = xray_detectors (detector) % pixelJaxisZ
     pixelWidth     = xray_detectors (detector) % pixelWidth
     resolution     = xray_detectors (detector) % resolution
     sideLength     = xray_detectors (detector) % sideLength
     tiltAngle      = xray_detectors (detector) % sideTiltingAngle
     tiltAxis       = xray_detectors (detector) % sideTiltingAxis
     time2record    = xray_detectors (detector) % time2record
     uIx            = xray_detectors (detector) % unitIaxisX
     uIy            = xray_detectors (detector) % unitIaxisY
     uIz            = xray_detectors (detector) % unitIaxisZ
     uJx            = xray_detectors (detector) % unitJaxisX
     uJy            = xray_detectors (detector) % unitJaxisY
     uJz            = xray_detectors (detector) % unitJaxisZ

     write (fileUnit,'(/)'        )
     write (fileUnit,'(a,i2)'     ) "               X-RAY DETECTOR NR ",detector
     write (fileUnit,'(/)'        )
     write (fileUnit,'(a,L1)'     ) " Is detector aligned wrt to X-ray point origin? = ", alignWRTorigin
     write (fileUnit,'(a,L1)'     ) " All X-rays perpendicular to detector screen?   = ", perpXrays
     write (fileUnit,'(a,a1)'     ) " Global coordinate axis used for side tilting   = ", tiltAxis
     write (fileUnit,'(a,i6)'     ) " Resolution (number of pixels per side)         = ", resolution
     write (fileUnit,'(a,es20.12)') " Detector distance from 3D domain center        = ", dist2DC
     write (fileUnit,'(a,es20.12)') " Detector distance from X-ray point origin      = ", dist2XO
     write (fileUnit,'(a,es20.12)') " Detector    center global x-coordinate         = ", centerX
     write (fileUnit,'(a,es20.12)') " Detector    center global y-coordinate         = ", centerY
     write (fileUnit,'(a,es20.12)') " Detector    center global z-coordinate         = ", centerZ
     write (fileUnit,'(a,es20.12)') " Lower  left corner global x-coordinate         = ", cLLx
     write (fileUnit,'(a,es20.12)') " Lower  left corner global y-coordinate         = ", cLLy
     write (fileUnit,'(a,es20.12)') " Lower  left corner global z-coordinate         = ", cLLz
     write (fileUnit,'(a,es20.12)') " Lower right corner global x-coordinate         = ", cLRx
     write (fileUnit,'(a,es20.12)') " Lower right corner global y-coordinate         = ", cLRy
     write (fileUnit,'(a,es20.12)') " Lower right corner global z-coordinate         = ", cLRz
     write (fileUnit,'(a,es20.12)') " Upper  left corner global x-coordinate         = ", cULx
     write (fileUnit,'(a,es20.12)') " Upper  left corner global y-coordinate         = ", cULy
     write (fileUnit,'(a,es20.12)') " Upper  left corner global z-coordinate         = ", cULz
     write (fileUnit,'(a,es20.12)') " Upper right corner global x-coordinate         = ", cURx
     write (fileUnit,'(a,es20.12)') " Upper right corner global y-coordinate         = ", cURy
     write (fileUnit,'(a,es20.12)') " Upper right corner global z-coordinate         = ", cURz
     write (fileUnit,'(a,es20.12)') " X-ray point origin global x-coordinate         = ", originX
     write (fileUnit,'(a,es20.12)') " X-ray point origin global y-coordinate         = ", originY
     write (fileUnit,'(a,es20.12)') " X-ray point origin global z-coordinate         = ", originZ
     write (fileUnit,'(a,es20.12)') " Square pixel width (unit: side length)         = ", pixelWidth
     write (fileUnit,'(a,es20.12)') " Detector square side length (cm)               = ", sideLength
     write (fileUnit,'(a,es20.12)') " Side tilting angle from tilting axis (degrees) = ", tiltAngle
     write (fileUnit,'(a,es20.12)') " Simulation time to  record X-rays (in sec)     = ", time2record
     write (fileUnit,'(a,es20.12)') " Normal unit vector  local x-coordinate         = ", nx
     write (fileUnit,'(a,es20.12)') " Normal unit vector  local y-coordinate         = ", ny
     write (fileUnit,'(a,es20.12)') " Normal unit vector  local z-coordinate         = ", nz
     write (fileUnit,'(a,es20.12)') " Unit  vector i axis local x-coordinate         = ", uIx
     write (fileUnit,'(a,es20.12)') " Unit  vector i axis local y-coordinate         = ", uIy
     write (fileUnit,'(a,es20.12)') " Unit  vector i axis local z-coordinate         = ", uIz
     write (fileUnit,'(a,es20.12)') " Unit  vector j axis local x-coordinate         = ", uJx
     write (fileUnit,'(a,es20.12)') " Unit  vector j axis local y-coordinate         = ", uJy
     write (fileUnit,'(a,es20.12)') " Unit  vector j axis local z-coordinate         = ", uJz
     write (fileUnit,'(a,es20.12)') " Pixel vector i axis local x-coordinate         = ", pixelIaxisX
     write (fileUnit,'(a,es20.12)') " Pixel vector i axis local y-coordinate         = ", pixelIaxisY
     write (fileUnit,'(a,es20.12)') " Pixel vector i axis local z-coordinate         = ", pixelIaxisZ
     write (fileUnit,'(a,es20.12)') " Pixel vector j axis local x-coordinate         = ", pixelJaxisX
     write (fileUnit,'(a,es20.12)') " Pixel vector j axis local y-coordinate         = ", pixelJaxisY
     write (fileUnit,'(a,es20.12)') " Pixel vector j axis local z-coordinate         = ", pixelJaxisZ
     write (fileUnit,'(a,i4)'     ) " Energy level count                             = ", energyLevels

     do level = 1, energyLevels
     energy   = xray_detectors (detector) % energyLevels    (level)
     fraction = xray_detectors (detector) % energyFractions (level)
     write (fileUnit,energyFormat ) " Energy in eV of X-rays (fraction)              = ", energy," (",fraction,")"
     end do
!
!
!     ...Print out distances between the 4 detector corners. These should equal to
!        the given detector side length.
!
!
     distLL2LR = sqrt ((cLLx - cLRx) ** 2 + (cLLy - cLRy) ** 2 + (cLLz - cLRz) ** 2)
     distLR2UR = sqrt ((cLRx - cURx) ** 2 + (cLRy - cURy) ** 2 + (cLRz - cURz) ** 2)
     distUR2UL = sqrt ((cURx - cULx) ** 2 + (cURy - cULy) ** 2 + (cURz - cULz) ** 2)
     distUL2LL = sqrt ((cULx - cLLx) ** 2 + (cULy - cLLy) ** 2 + (cULz - cLLz) ** 2)

     write (fileUnit,'(a,es20.12)') " Distance from corner LL to corner LR           = ", distLL2LR
     write (fileUnit,'(a,es20.12)') " Distance from corner LR to corner UR           = ", distLR2UR
     write (fileUnit,'(a,es20.12)') " Distance from corner UR to corner UL           = ", distUR2UL
     write (fileUnit,'(a,es20.12)') " Distance from corner UL to corner LL           = ", distUL2LL
!
!
!     ...Print out maximum deviation from right hand rule vector triple (uI,uJ,n).
!
!        We should have: uJ x uI - n = 0 (3 components)
!                        uI x n - uJ = 0 (3 components)
!                        uJ x n + uI = 0 (3 components)
!
!        The absolute maximum deviation from 0 is recorded for all 9 components and printed.
!
!
     comp (1) = abs (uJy * uIz - uJz * uIy - nx)
     comp (2) = abs (uJz * uIx - uJx * uIz - ny)
     comp (3) = abs (uJx * uIy - uJy * uIx - nz)

     comp (4) = abs (uIy * nz - uIz * ny - uJx)
     comp (5) = abs (uIz * nx - uIx * nz - uJy)
     comp (6) = abs (uIx * ny - uIy * nx - uJz)

     comp (7) = abs (uJy * nz - uJz * ny + uIx)
     comp (8) = abs (uJz * nx - uJx * nz + uIy)
     comp (9) = abs (uJx * ny - uJy * nx + uIz)

     maxDev = maxval (comp (1:9))

     write (fileUnit,'(a,es20.12)') " Max dev of (uI,uJ,n) from right hand rule      = ", maxDev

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
end subroutine xray_printDetectorsData
