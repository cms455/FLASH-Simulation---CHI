!!****if* source/physics/materialProperties/Opacity/OpacityMain/Multispecies/method/Zeldovich/op_writeZeldovich
!!
!! NAME
!!
!!  op_writeZeldovich
!!
!! SYNOPSIS
!!
!!  call op_writeZeldovich ()
!!
!! DESCRIPTION
!!
!!  Prints out the zeldovich Opacities for each species. Only those opacities
!!  are printed which were actually generated for each species.
!!
!! ARGUMENTS
!!
!!***
subroutine op_writeZeldovich ()

  use Opacity_data,    ONLY : op_totalSpecies,       &
                              op_absorptionKind,     &
                              op_emissionKind,       &
                              op_transportKind,      &
                              op_speciesOpacities

  implicit none

#include "Opacity.h"
#include "constants.h"

  logical :: needZeldovich
  integer :: fileUnit, ut_getFreeFileUnit
  integer :: species
!
!
!   ...Open the printout file. 
!
!
  fileUnit = ut_getFreeFileUnit ()

  open (unit = fileUnit, &
        file = "opacity_printout_zeldovich.txt", &
        form = 'formatted')
!
!
!   ...Print out the title. 
!
!
  write (fileUnit,*)
  write (fileUnit,*) "   OPACITY PRINTOUT (in units of 1/cm)"
  write (fileUnit,*)
!
!
!   ...Loop over all species. 
!
!
  do species = 1,op_totalSpecies

     needZeldovich =     (op_absorptionKind (species) == OP_ZELDOVICH) &
                    .or. (op_emissionKind   (species) == OP_ZELDOVICH) &
                    .or. (op_transportKind  (species) == OP_ZELDOVICH)

     if (needZeldovich) then

         write (fileUnit,*)
         write (fileUnit,*) ' ------- Species # ',species,' -------'
         write (fileUnit,*)

         if (op_absorptionKind (species) == OP_ZELDOVICH) then
             write (fileUnit,'(1X,A22,ES14.6)') 'Absorption = ', &
                                                 op_speciesOpacities (ABSORPTION,species)
         end if

         if (op_emissionKind (species) == OP_ZELDOVICH) then
             write (fileUnit,'(1X,A22,ES14.6)') 'Emission = ', &
                                                 op_speciesOpacities (EMISSION,species)
         end if

         if (op_transportKind (species) == OP_ZELDOVICH) then
             write (fileUnit,'(1X,A22,ES14.6)') 'Transport = ', &
                                                 op_speciesOpacities (TRANSPORT,species)
         end if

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
end subroutine op_writeZeldovich
