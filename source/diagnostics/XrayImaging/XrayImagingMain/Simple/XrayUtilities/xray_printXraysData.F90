!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayUtilities/xray_printXraysData
!!
!! NAME
!!
!!  xray_printXraysData
!!
!! SYNOPSIS
!!
!!  call xray_printXraysData (integer, intent (in)           :: detectorsBatchNr,
!!                            integer, intent (in)           :: processorID,
!!                            real,    intent (in)           :: timeSimulation,
!!                            integer, intent (in), optional :: fileTagNumber)
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the generated data for all X-rays
!!  during the current detectors batch nr. The information is written out to a file named:
!!
!!   <basenm> printXraysDetBatch <detectorsBatchNr> Proc <processorID> _ <timeSimulation>.txt
!!
!!  where <basenm> is the runtime parameter for output file names, <detectorsBatchNr> is
!!  the current detectors batch number,  <processorID> is the processor ID and <timeSimulation>
!!  is the current simulation time. An optional file tag number can be appended as _<fileTagNumber>,
!!  for cases where several calls to this printing routine needs to be made for the same detector
!!  batch and time simulation (for example to check different X-ray attenuation values).
!!
!! ARGUMENTS
!!
!!  detectorsBatchNr : current detectors batch number
!!  processorID      : processor identification number
!!  timeSimulation   : current simulation time
!!  fileTagNumber    : optional tag number for distinction
!!
!!***

subroutine xray_printXraysData (detectorsBatchNr, processorID, timeSimulation, fileTagNumber)

  use XrayImaging_data,  ONLY : xray_baseName,          &
                                xray_globalMe,          &
                                xray_XrayCount,         &
                                xray_Xrays,             &
                                xray_XraysBatchDetector

  implicit none
   
#include "Flash.h"
#include "XrayImaging.h"
#include "constants.h"

  integer, intent (in)           :: detectorsBatchNr
  integer, intent (in)           :: processorID
  real,    intent (in)           :: timeSimulation
  integer, intent (in), optional :: fileTagNumber

  character (len = 4                ) :: charBatchNr
  character (len = 4                ) :: charProcID
  character (len = 2                ) :: charTagNr
  character (len = 20               ) :: charTime
  character (len = MAX_STRING_LENGTH) :: fileName

  integer :: blockID
  integer :: detector
  integer :: fileUnit
  integer :: pixelI, pixelJ
  integer :: ut_getFreeFileUnit
  integer :: xray, xrayTag

  real    :: attenuation
  real    :: dirX, dirY, dirZ
  real    :: posX, posY, posZ
!
!
!   ...Immediate return, if no X-rays present.
!
!
  if (xray_XrayCount < 1) then
      return
  end if
!
!
!   ...Open the printout file.
!
!
  write (charTime,   '(es20.3)') timeSimulation
  write (charBatchNr,'(I4.4)'  ) detectorsBatchNr       ! this transforms a number N into 000N
  write (charProcID, '(I4.4)'  ) processorID            ! this transforms a number N into 000N

  charTime = adjustl (charTime)                         ! remove empty characters on left
  fileUnit = ut_getFreeFileUnit ()

  fileName = trim (xray_baseName) // &
             "printXraysDetBatch" // &
             charBatchNr          // &
             "Proc"               // &
             charProcID           // &
             "_"                  // &
             trim (charTime)

  if (present (fileTagNumber)) then
      write (charTagNr,'(I2.2)'  ) fileTagNumber        ! this transforms a number N into 0N
      fileName = trim (fileName) // "_Tag" // charTagNr // ".txt"
  else
      fileName = trim (fileName) // ".txt"
  end if

  open (fileUnit, file = fileName)
!
!
!     ...Print out the X-ray positions.
!
!
  detector = xray_XraysBatchDetector

  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "                    X-RAY GLOBAL POSITIONS"
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') " Xray Nr  Detector  Pixel (I,J)            X                   Y                   Z"
  write (fileUnit,'(a)') " --------------------------------------------------------------------------------------------"

  do xray = 1, xray_XrayCount

     pixelI = int (xray_Xrays (XRAY_PXLI,xray))
     pixelJ = int (xray_Xrays (XRAY_PXLJ,xray))
     posX   =      xray_Xrays (XRAY_POSX,xray)
     posY   =      xray_Xrays (XRAY_POSY,xray)
     posZ   =      xray_Xrays (XRAY_POSZ,xray)

     write (fileUnit,'(i7,5x,i3,5x,2i5,3x,3es20.12)') xray , detector, pixelI, pixelJ, posX , posY , posZ

  end do
!
!
!     ...Print out the X-ray direction vectors.
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "                       X-RAY DIRECTION VECTORS"
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') " Xray Nr           X                   Y                   Z"
  write (fileUnit,'(a)') " --------------------------------------------------------------------"

  do xray = 1, xray_XrayCount

     dirX = xray_Xrays (XRAY_DIRX,xray)
     dirY = xray_Xrays (XRAY_DIRY,xray)
     dirZ = xray_Xrays (XRAY_DIRZ,xray)

     write (fileUnit,'(i7,2x,3es20.12)') xray , dirX , dirY , dirZ

  end do
!
!
!     ...Print out the X-rays block ID number, unique tag and detector number.
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "   X-RAY BLOCK ID  &  UNIQUE TAG & DETECTOR # & ATTENUATION (+ve exponent value)"
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') " Xray Nr  Block ID  Unique Tag   Detector #       Attenuation"
  write (fileUnit,'(a)') " ---------------------------------------------------------------"

  do xray = 1, xray_XrayCount

     blockID     = int (xray_Xrays (XRAY_BLCK,xray))
     xrayTag     = int (xray_Xrays (XRAY_TAGS,xray))
     attenuation =      xray_Xrays (XRAY_ATTN,xray)

     write (fileUnit,'(i7,3x,i6,4x,i7,8x,i4,5x,es20.12)') xray , blockID, xrayTag, detector, attenuation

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
end subroutine xray_printXraysData
