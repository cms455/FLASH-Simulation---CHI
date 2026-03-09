!!****if* source/physics/materialProperties/Conductivity/ConductivityMain/PowerLaw-gray/Conductivity
!!
!! NAME
!!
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
!!   Thermal conductivity and diffusion coefficient given by a power law;
!!   this includes Spitzer (1962) by choosing runtime parameters appropriately.
!!
!! ARGUMENTS
!!
!!   solnVec  :   solution state, a vector from UNK with all variables
!!   cond       :   conductivities (parallel, perpendicular, cross)
!!   diff_coeff :   diffusion coefficients ( = cond/(rho*cv))
!!   component  :   In 3T applications, select component for which conductivity
!!                  and diffusivity are requested, 1 for ions, 2 for electrons, 
!!                  3 for radiation.
!!
!!  NOTES
!!   See: Spitzer L. 1962, In: `Physics of fully ionized gases', 
!!   (New York: Wiley Interscience)
!!
!!  MODIFICATION HISTORY
!!
!!   Initial: K. Weide March 2010
!!            E. Hansen July 2020 - new fullState version
!!            E. Hansne March 2023 - new Conductivity() version
!!
!!***



subroutine Conductivity(solnVec,cond,diff_coeff, component)

  use Conductivity_data, ONLY: cond_useConductivity, cond_meshMe, &
       cond_TemperatureExponent, cond_K0, cond_alpha, Raddiff_K0r, Raddiff_TemperatureExponent
  use Eos_interface, ONLY : Eos
  use cond_interface,ONLY: cond_getCv
 
  implicit none
  
#include "constants.h"  
#include "Flash.h"
#include "Eos.h"
  
  real,    target,   intent(IN) :: solnVec(NUNK_VARS)
  real, OPTIONAL, intent(OUT) ::  diff_coeff(3), cond(3)
  integer, OPTIONAL, intent(IN) :: component

  real :: xtemp, xden, condLoc, diff_coeffLoc
  real, dimension(NSPECIES) :: massfrac
  integer :: componentLoc, tempToUse

  real, dimension(EOS_NUM) :: eos_arr

  logical, dimension(EOS_VARS+1:EOS_NUM) :: mask
  integer :: mode, vecLen
  
  real :: ck, C, cv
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
     tempToUse = TRAD_VAR
#endif
  end select

  xden = solnVec(DENS_VAR)
  xtemp = solnVec(tempToUse)
  massfrac = solnVec(SPECIES_BEGIN:SPECIES_END)

  !Based on a switch we determine, which to compute.
  if (component == 3) then !! Rad Diffusivity
      ! Rad DiffCoeff = C / 3*K, C-Speed of light, K-Opacity, K=K0*T**n, 
      ! T would be the material temperature.
      ! K0,n can be specified in flash.par

      !call PhysicalConstants_get("speed of light",C)

      !cond = Raddiff_K0r*(xtemp**Raddiff_TemperatureExponent)

      !diff_coeff = (C/(3.0*cond))

      cexp = Raddiff_TemperatureExponent
      ck   = Raddiff_K0r
      condLoc       = ck*xtemp**cexp
      vecLen = 1
      mode = MODE_DENS_TEMP
      eos_arr(EOS_TEMP) = xtemp
      eos_arr(EOS_DENS) = xden

      mask = .false. 
      mask(EOS_CV) = .true.
      !! mask(EOS_CP) = .true.
      mask(EOS_DET) = .true.

      call Eos(mode,vecLen,eos_arr,massfrac,mask)
      diff_coeffLoc = condLoc/(xden*eos_arr(EOS_CV))

     
  else if (component == 2) then      ! Electron Conductivity  (Power Law)

      cexp = cond_TemperatureExponent
      ck   = cond_K0
      condLoc       = ck*xtemp**cexp

      cv = cond_getCv(component=component,solnVec=solnVec)

      diff_coeffLoc = condLoc/(xden*cv)

   else

      if (cond_meshMe == MASTER_PE) &
           print*,'Conductivity: requested invalid component',component
      call Driver_abortFlash("Conductivity: requested invalid component")

 endif

#endif

  !! This is an isotropic implementation, so all components are equal
  if(present(cond)) cond(:) = condLoc
  if(present(diff_coeff)) diff_coeff(:) = diff_coeffLoc

end subroutine Conductivity

