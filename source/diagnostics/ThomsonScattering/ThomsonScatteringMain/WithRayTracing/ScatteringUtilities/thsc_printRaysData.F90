!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_printRaysData
!!
!! NAME
!!
!!  thsc_printRaysData
!!
!! SYNOPSIS
!!
!!  call thsc_printRaysData (character (len=*), intent (in) :: fileLabel,
!!                           integer,           intent (in) :: processorID)
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the generated data for all Thomson
!!  rays on the current processor to a text file. The information is written out to a file named
!!  <basenm><fileLabel><processorID>.txt, where <basenm> is the runtime parameter for output
!!  file names, <fileLabel> the chosen label of the file and <processorID> is the current
!!  processor. The use of different labels for <fileLabel> allows printing of the ray data
!!  at different stages of the simulation, without losing previous printed ray data.
!!
!! ARGUMENTS
!!
!!  fileLabel   : the label of the printout file
!!  processorID : processor identification number
!!
!!***

subroutine thsc_printRaysData (fileLabel, processorID)

  use ThomsonScattering_data,  ONLY : thsc_baseName, &
                                      thsc_rayCount, &
                                      thsc_rays

  implicit none
   
#include "Flash.h"
#include "ThomsonScattering.h"
#include "constants.h"

  character (len=*), intent (in) :: fileLabel
  integer,           intent (in) :: processorID

  character (len = 4                ) :: charPID
  character (len = MAX_STRING_LENGTH) :: fileName

  integer :: blockID
  integer :: fileUnit
  integer :: ray, rayTag, rayType
  integer :: ut_getFreeFileUnit

  real    :: posX, posY, posZ
  real    :: velX, velY, velZ
!
!
!   ...Immediate return, if no rays present.
!
!
  if (thsc_rayCount < 1) then
      return
  end if
!
!
!   ...Open the (label and processor specific) printout file.
!
!
  write (charPID,'(I4.4)') processorID  ! this transforms a number N into 000N

  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (thsc_baseName) // trim (adjustl (fileLabel)) // charPID // ".txt"

  open (fileUnit, file = fileName)
!
!
!     ...Print out the Thomson rays position.
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "                         RAY POSITIONS"
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "   Ray  Nr               X                Y                Z"
  write (fileUnit,'(a)') " --------------------------------------------------------------------"

  do ray = 1, thsc_rayCount

     posX = thsc_rays (TRAY_POSX, ray)
     posY = thsc_rays (TRAY_POSY, ray)
     posZ = thsc_rays (TRAY_POSZ, ray)

     write (fileUnit,'(i6,3x,3es20.12)') ray , posX , posY , posZ

  end do
!
!
!     ...Print out the Thomson rays velocity.
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "                         RAY VELOCITIES"
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "   Ray  Nr               X                Y                Z"
  write (fileUnit,'(a)') " --------------------------------------------------------------------"

  do ray = 1, thsc_rayCount

     velX = thsc_rays (TRAY_VELX,ray)
     velY = thsc_rays (TRAY_VELY,ray)
     velZ = thsc_rays (TRAY_VELZ,ray)

     write (fileUnit,'(i6,3x,3es20.12)') ray , velX , velY , velZ

  end do
!
!
!     ...Print out the Thomson rays block ID number, globally unique tag and the ray type.
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "  RAY BLOCK ID , GLOBAL TAG , RAY TYPE"
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "   Ray  Nr  Block ID  Global Tag   Type"
  write (fileUnit,'(a)') " -------------------------------------------"

  do ray = 1, thsc_rayCount

     blockID  = int (thsc_rays (TRAY_BLCK, ray))
     rayTag   = int (thsc_rays (TRAY_TAGS, ray))
     rayType  = int (thsc_rays (TRAY_TYPE, ray))

     if (rayType == TRAY_LASERTYPE) then
         write (fileUnit,'(i6,3x,i6,i10,2x,a8)') ray , blockID, rayTag, '  laser '
     else if (rayType == TRAY_DETECTORTYPE) then
         write (fileUnit,'(i6,3x,i6,i10,2x,a8)') ray , blockID, rayTag, 'detector'
     else
         write (fileUnit,'(i6,3x,i6,i10,2x,a8)') ray , blockID, rayTag, ' unknown'
     end if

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
end subroutine thsc_printRaysData
