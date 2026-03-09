!!****if* source/physics/materialProperties/Viscosity/Viscosity_fullState
!!
!! NAME
!!  Viscosity_fullState
!!
!! SYNOPSIS
!!  call Viscosity_fullState(real(in)    :: solnVec(NUNK_VARS),
!!                     OPTIONAL,real(out)   :: isochoricVisc,
!!                     OPTIONAL,real(out)   :: diffCoeff,
!!                     OPTIONAL,integer(in) :: component)
!!
!! DESCRIPTION
!!
!! Computes the Spitzer ion viscosity for all materials,
!! including those with Z > 1. The specific equations used here all
!! come from "Physics of Fully Ionized Gases" by Lyman Spitzer
!!
!!  The stub implementation returns dynamicVisc = kinemVisc = 0
!!
!! ARGUMENTS
!!
!!   solnVec  :   solution state, a vector from UNK with all variables
!!   dynamicVisc  :   dynamic viscosity
!!   kinemVisc :   kinemVisc ( = dynamicVisc/rho)
!!   component  :   In 3T applications, select component for which conductivity
!!                  and diffusivity are requested, 1 for ions, 2 for electrons, 
!!                  3 for radiation.
!!
!!***

#include "Flash.h"


subroutine Viscosity_fullState(solnVec,viscDynamic,viscKinematic,component)
  implicit none

  real,    target,   intent(IN) :: solnVec(NUNK_VARS)
  real,    OPTIONAL, intent(OUT)  :: viscDynamic
  real,    OPTIONAL, intent(OUT)  :: viscKinematic
  integer, OPTIONAL, intent(IN) :: component

  !Stub
  viscDynamic = 0
  viscKinematic = 0
  if(present(viscDynamic)) viscDynamic = 0
  if(present(viscKinematic)) viscKinematic = 0
  
end subroutine Viscosity_fullState
