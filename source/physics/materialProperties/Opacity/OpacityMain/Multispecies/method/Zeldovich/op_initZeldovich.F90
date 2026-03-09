!!****if* source/physics/materialProperties/Opacity/OpacityMain/Multispecies/method/Zeldovich/op_initZeldovich
!!
!! NAME
!!
!!  op_initZeldovich
!!
!! SYNOPSIS
!!
!!  call op_initZeldovich ()
!!
!! DESCRIPTION
!!
!!  Inititalizes the zeldovich section of the opacity unit.
!!
!! ARGUMENTS
!!
!!***
subroutine op_initZeldovich ()

  use Driver_interface,     ONLY : Driver_abortFlash

  use Opacity_data,         ONLY : op_totalSpecies,         &
                                   op_absorptionKind,       &
                                   op_emissionKind,         &
                                   op_transportKind,        &
                                   op_writeOpacityInfo

  use op_zeldovichData,      ONLY : op_initializedZeldovich

  use op_interface,         ONLY : op_writeZeldovich

  use Simulation_interface, ONLY : Simulation_mapIntToStr

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get, &
                                          RuntimeParameters_mapStrToInt

  implicit none

#include "Flash.h"
#include "Opacity.h"
#include "constants.h"

  character (len=20) :: spec_str
  character (len=MAX_STRING_LENGTH) :: str
  character (len=MAX_STRING_LENGTH) :: rtpar

  integer :: species
  integer :: status
  integer :: absorptionKind
  integer :: emissionKind
  integer :: transportKind
!
!
!    ...Safety net.
!
!
  if (op_totalSpecies < 1) then
      call Driver_abortFlash ('[op_initZeldovich] ERROR: No species present!')
  end if
!
!
!
!    ...Read in the needed info from the runtime parameters and set
!       the handle arrays.
!
!
  do species = 1,op_totalSpecies
     call Simulation_mapIntToStr(species+SPECIES_BEGIN-1,spec_str,MAPBLOCK_UNK)

     write(rtpar,'(3a)') "op_", trim(spec_str), "Absorb"
     call RuntimeParameters_get(rtpar, str)
     call RuntimeParameters_mapStrToInt(str,absorptionKind)

     write(rtpar,'(3a)') "op_", trim(spec_str), "Emiss"
     call RuntimeParameters_get(rtpar, str)
     call RuntimeParameters_mapStrToInt(str,emissionKind)

     write(rtpar,'(3a)') "op_", trim(spec_str), "Trans"
     call RuntimeParameters_get(rtpar, str)
     call RuntimeParameters_mapStrToInt(str,transportKind)

     if (absorptionKind == OP_ZELDOVICH) then
         op_absorptionKind     (species) = OP_ZELDOVICH
     end if

     if (emissionKind == OP_ZELDOVICH) then
         op_emissionKind     (species) = OP_ZELDOVICH
     end if

     if (transportKind == OP_ZELDOVICH) then
         op_transportKind     (species) = OP_ZELDOVICH
     end if

  end do
!
!
!    ...Write out the initial opacities to file (if requested).
!
!
  if (op_writeOpacityInfo) then
      call op_writeZeldovich ()
  end if
!
!
!    ...Set initialization status.
!
!
  op_initializedZeldovich = .true.
!
!
!   ...Ready! 
!
!
  return
end subroutine op_initZeldovich
