!!****if* source/physics/materialProperties/Opacity/OpacityMain/Multispecies/method/Zeldovich/op_getSpeciesZeldovichOpacities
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
!!  particular species. Calculated via analytical equations from Zel'Dovich 2002
!!  book: "Physics of shock waves and high-temperature hydrodynamic phenomena"
!!
!! ARGUMENTS
!!
!!   species   : The species index
!!   soln : The solution vector for the cell
!!
!!***
subroutine op_getSpeciesZeldovichOpacities (species, soln)

  use Opacity_data,    ONLY : op_absorptionKind,     &
                              op_emissionKind,       &
                              op_transportKind,      &
                              op_speciesOpacities
  use Eos_interface, ONLY: Eos_getAbarZbar

  implicit none
  
#include "Opacity.h"
#include "constants.h"
#include "Flash.h"
  
  integer, intent (in) :: species
  real, intent(in), dimension(:) :: soln

  real :: abar, zbar, rho, tele_keV
!
!
!   ...Copy the stored values.
!
!
  call Eos_getAbarZbar(solnVec=soln,abar=abar,zbar=zbar)
  rho = soln(DENS_VAR)
#ifdef TELE_VAR
  tele_keV = max(soln(TELE_VAR)/11604.5221/1000., 0.001)
#else
  tele_keV = max(soln(TEMP_VAR)/11604.5221/1000., 0.001)
#endif  


  if (op_absorptionKind (species) == OP_ZELDOVICH) then
      op_speciesOpacities (ABSORPTION,species) = 0.43*zbar**3*rho**2/(abar**2*tele_keV**3.5) / rho
  end if

  if (op_emissionKind (species) == OP_ZELDOVICH) then
      op_speciesOpacities (  EMISSION,species) = 0.43*zbar**3*rho**2/(abar**2*tele_keV**3.5) / rho
  end if

  if (op_transportKind (species) == OP_ZELDOVICH) then
      op_speciesOpacities ( TRANSPORT,species) = 0.014*zbar**3*rho**2/(abar**2*tele_keV**3.5) / rho
  end if
!
!
!   ...Ready! 
!
!
  return
end subroutine op_getSpeciesZeldovichOpacities
