!!****if* source/physics/materialProperties/Conductivity/ConductivityMain/PowerLaw/Conductivity
!!
!! NAME
!!  Conductivity
!!
!! SYNOPSIS
!!  call Conductivity(real(in)    :: solnVec(NUNK_VARS),
!!           OPTIONAL,real(out)   :: cond(3),
!!           OPTIONAL,real(out)   :: diff_coeff(3),
!!           OPTIONAL,integer(in) :: component)
!!
!! DESCRIPTION
!!
!!   Thermal conductivity and diffusion coefficient given by a power law;
!!   this includes Spitzer (1962)
!!
!! ARGUMENTS
!!
!!   solnVec  :   solution state, a vector from UNK with all variables
!!   cond       :   conductivities (parallel, perpendicular, cross)
!!   diff_coeff :   diffusion coefficients ( = cond/(rho*cv))
!!   component  :   In 3T applications, select component for which conductivity
!!                  and diffusivity are reqested, 1 for ions, 2 for electrons, 
!!                  3 for radiation.
!!
!!  NOTES
!!   See: Spitzer L. 1962, In: `Physics of fully ionized gases', 
!!   (New York: Wiley Interscience)
!!
!!  MODIFICATION HISTORY
!!
!!   Initial: K. Weide March 2010
!!            K. Weide Feb   2019 - simplified, usecond_getCv
!!            E. Hansen July 2020 - new fullState version
!!            E. Hansne March 2023 - new Conductivity() version
!!
!!***



subroutine Conductivity(solnVec,cond,diff_coeff,component)

  use Conductivity_data, ONLY: cond_useConductivity,  &
       cond_TemperatureExponent, cond_K0, cond_alpha, &
       cond_DensityExponent 
  use cond_interface,ONLY: cond_getCv
  implicit none
  
#include "Flash.h"
  
  real,    target,   intent(IN) :: solnVec(NUNK_VARS)
  real, OPTIONAL, intent(OUT) ::  diff_coeff(3), cond(3)
  integer, OPTIONAL, intent(IN) :: component

  real :: xtemp, xden, condLoc, diff_coeffLoc
  integer :: componentLoc, tempToUse

  real :: ck
  real :: dexp
  real :: cexp

#if defined(DENS_VAR) && defined(TEMP_VAR)
  if (present(component)) then
     componentLoc = component
  else
     componentLoc = 0
  end if

  tempToUse = TEMP_VAR

  select case (componentLoc)
  case(1)
#ifdef TION_VAR
     tempToUse = TION_VAR
#endif
  case(2)
#ifdef TELE_VAR
     tempToUse = TELE_VAR
#endif
  case(3)
#ifdef TRAD_VAR
     call Driver_abortFlash("[Conductivity] PowerLaw conductivity does not work with radiation")
#endif
  end select

  if (cond_useConductivity) then
     xden = solnVec(DENS_VAR)
     xtemp = solnVec(tempToUse)

     cexp = cond_TemperatureExponent
     dexp = cond_DensityExponent
     ck   = cond_K0
     if (xtemp*xden .NE. 0.0) then
        condLoc       = ck*(xtemp**cexp)*(xden**dexp)
        diff_coeffLoc = condLoc/(xden*cond_getCv(component=component,solnVec=solnVec))
     else
        condLoc = 0.0
        diff_coeffLoc = 0.0
     end if
  
  else
     condLoc = 0.0
     diff_coeffLoc = 0.0
  end if

#endif

  !! This is an isotropic implementation, so all components are equal
  if(present(cond)) cond(:) = condLoc
  if(present(diff_coeff)) diff_coeff(:) = diff_coeffLoc

end subroutine Conductivity

