!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_printProtonsData
!!
!! NAME
!!
!!  pem_printProtonsData
!!
!! SYNOPSIS
!!
!!  call pem_printProtonsData (character (len=*), intent (in) :: fileLabel,
!!                             integer,           intent (in) :: processorID)
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the generated data for all emission
!!  protons on the current processor to a text file. The information is written out to a file
!!  named <basenm><fileLabel><processorID>.txt, where <basenm> is the runtime parameter for
!!  output file names, <fileLabel> the chosen label of the file and <processorID> is the current
!!  processor. The use of different labels for <fileLabel> allows printing of the proton data
!!  at different stages of the simulation, without losing previous printed proton data.
!!
!! ARGUMENTS
!!
!!  fileLabel   : the label of the printout file
!!  processorID : processor identification number
!!
!!***

subroutine pem_printProtonsData (fileLabel, processorID)

  use ProtonEmission_data,  ONLY : pem_baseName,    &
                                   pem_protonCount, &
                                   pem_protons

  implicit none
   
#include "Flash.h"
#include "ProtonEmission.h"
#include "constants.h"

  character (len=*), intent (in) :: fileLabel
  integer,           intent (in) :: processorID

  character (len = 4                ) :: charPID
  character (len = MAX_STRING_LENGTH) :: fileName

  integer :: blockID
  integer :: fileUnit
  integer :: proton
  integer :: protonTag
  integer :: ut_getFreeFileUnit

  real    :: posX, posY, posZ
  real    :: velX, velY, velZ
!
!
!   ...Immediate return, if no protons present.
!
!
  if (pem_protonCount < 1) then
      return
  end if
!
!
!   ...Open the (label and processor specific) printout file.
!
!
  write (charPID,'(I4.4)') processorID  ! this transforms a number N into 000N

  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (pem_baseName) // trim (fileLabel) // charPID // ".txt"

  open (fileUnit, file = fileName)
!
!
!     ...Print out the protons position.
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "                EMISSION PROTON POSITIONS"
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') " Proton Nr               X                Y                Z"
  write (fileUnit,'(a)') " --------------------------------------------------------------------"

  do proton = 1, pem_protonCount

     posX = pem_protons (EMPROTON_POSX,proton)
     posY = pem_protons (EMPROTON_POSY,proton)
     posZ = pem_protons (EMPROTON_POSZ,proton)

     write (fileUnit,'(i6,3x,3es20.12)') proton , posX , posY , posZ

  end do
!
!
!     ...Print out the protons velocity.
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "                EMISSION PROTON VELOCITIES"
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') " Proton Nr               X                Y                Z"
  write (fileUnit,'(a)') " --------------------------------------------------------------------"

  do proton = 1, pem_protonCount

     velX = pem_protons (EMPROTON_VELX,proton)
     velY = pem_protons (EMPROTON_VELY,proton)
     velZ = pem_protons (EMPROTON_VELZ,proton)

     write (fileUnit,'(i6,3x,3es20.12)') proton , velX , velY , velZ

  end do
!
!
!     ...Print out the protons block ID number and globally unique tag.
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "  PROTON BLOCK ID  &  GLOBAL TAG"
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') " Proton Nr  Block ID  Global Tag"
  write (fileUnit,'(a)') " -------------------------------"

  do proton = 1, pem_protonCount

     blockID   = int (pem_protons (EMPROTON_BLCK,proton))
     protonTag = int (pem_protons (EMPROTON_TAGS,proton))

     write (fileUnit,'(i6,3x,i6,i10)') proton , blockID, protonTag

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
end subroutine pem_printProtonsData
