!!****if* source/physics/materialProperties/Opacity/localAPI/op_getSpeciesZeldovichOpacities
!!
!! NAME
!!
!!  op_getSpeciesZeldovichOpacities
!!
!! SYNOPSIS
!!
!!  call op_getSpeciesZeldovichOpacities (integer (in) :: species)
!!
!! DESCRIPTION
!!
!!  Gets the zeldovich absorption, emission and/or transport opacities for a
!!  particular species.
!!
!! ARGUMENTS
!!
!!   species   : The species index
!!   soln : The solution vector for the cell
!!
!!***
subroutine op_getSpeciesZeldovichOpacities (species, soln)

  implicit none

  integer, intent (in) :: species
  real, intent(in), dimension(:) :: soln
  
  return
end subroutine op_getSpeciesZeldovichOpacities
