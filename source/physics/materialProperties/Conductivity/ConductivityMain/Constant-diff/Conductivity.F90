!!****if* source/physics/materialProperties/Conductivity/ConductivityMain/Constant-diff/Conductivity
!!
!! NAME
!!  Conductivity
!!
!! SYNOPSIS
!!  call Conductivity(real(in)    :: solnVec(NUNK_VARS),
!!           OPTIONAL,real(out)   :: isochoricCond(3),
!!           OPTIONAL,real(out)   :: diffCoeff(3),
!!           OPTIONAL,integer(in) :: component)
!!
!! DESCRIPTION
!!
!!  The following applies in the context of the"Constant-diff" implementation of
!!  anisotropic Conductivity:
!!
!!  This implementation returns constant values for the three diffusivity
!!  coefficients, which come directly from runtime parameters.
!!
!! ARGUMENTS
!!
!!   solnVec  :   solution state, a vector from UNK with all variables
!!   isochoricCond  :   isochoric conductivities (parallel, perpendicular, cross)
!!   diffCoeff :   diffusion coefficients ( = isochoricCond/(rho*cv))
!!   component  :   In 3T applications, select component for which conductivity
!!                  and diffusivity are requested, 1 for ions, 2 for electrons, 
!!                  3 for radiation.
!!
!!
!!
!!***

#include "Flash.h"

subroutine Conductivity(solnVec,isochoricCond,diffCoeff,component)
  use cond_interface,  ONLY: cond_getCv
  use Conductivity_data, ONLY: cond_diffConstantParallel, cond_diffConstantPerpendicular, cond_diffConstantCross, &
                               cond_diffConstant
  use cond_commonData, ONLY:   cond_useConductivity

  implicit none

  real,    target,   intent(IN) :: solnVec(NUNK_VARS)
  real,    OPTIONAL, intent(OUT)  :: diffCoeff(3)
  real,    OPTIONAL, intent(OUT)  :: isochoricCond(3)
  integer, OPTIONAL, intent(IN) :: component

  real :: isochoricCondLoc(3), diffCoeffLoc(3)
  real :: cv

  isochoricCondLoc(:) = 0.0
  diffCoeffLoc(:) = 0.0
  
#ifdef DENS_VAR

  if (cond_useConductivity) then
     diffCoeffLoc(1) = cond_diffConstantParallel
     diffCoeffLoc(2) = cond_diffConstantPerpendicular
     diffCoeffLoc(3) = cond_diffConstantCross
   
     !! All components overwritten if diffConstant has been set
     if (cond_diffConstant /= 0.) diffCoeffLoc(:) = cond_diffConstant

     if (present(isochoricCond)) then
        isochoricCondLoc(:) = (diffCoeffLoc(:) * &
             cond_getCv(component=component,solnVec=solnVec) * solnVec(DENS_VAR))
     end if
  end if
#endif

  if(present(isochoricCond)) isochoricCond(:) = isochoricCondLoc(:)
  if(present(diffCoeff)) diffCoeff(:) = diffCoeffLoc(:)

end subroutine Conductivity
