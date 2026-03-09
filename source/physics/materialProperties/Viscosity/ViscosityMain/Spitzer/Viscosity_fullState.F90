!!****if* source/physics/materialProperties/Viscosity/ViscosityMain/SpitzerHighZ/Viscosity_fullState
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
!! come from "Physics of Fully Ionized Gases" by Lyman Soitzer.
!!
!!  Returns both dynamic and kinematic viscosity.
!!
!! ARGUMENTS
!!
!!   solnVec  :   solution state, a vector from UNK with all variables
!!   dynamicVisc: Dynamic Viscosity
!!   kinemVisc :   Kinematic Viscosity ( = dynamicVisc/rho)
!!   component  :   In 3T applications, select component for which conductivity
!!                  and diffusivity are requested, 1 for ions, 2 for electrons, 
!!                  3 for radiation.
!!
!!***

#include "Flash.h"
#include "constants.h"  
#include "Eos.h"


subroutine Viscosity_fullState(solnVec,dynamicVisc,kinemVisc,component)

  use Viscosity_interface, ONLY: Viscosity  
  use Viscosity_data, ONLY: visc_useViscosity, visc_navo
  use Eos_interface, ONLY: Eos, Eos_getAbarZbar, Eos_getTempData



  implicit none

  real,    target,   intent(IN) :: solnVec(NUNK_VARS)
  real,    OPTIONAL, intent(OUT)  :: dynamicVisc
  real,    OPTIONAL, intent(OUT)  :: kinemVisc
  integer, OPTIONAL, intent(IN) :: component

  real, pointer :: massfrac(:)

  real :: dynamicViscLoc, kinemViscLoc
  integer :: componentLoc, tempToUse
  real :: ll
  real :: dens
  real :: abar, zbar, nion
  logical :: useTion, useTele 
  integer :: tionVar, teleVar 

  real, parameter :: cexp = 2.21E-15 !Units of  [g * cm^-1 * s^-1 * T^-5/2 ] Temp in Kelvin
 
  call Eos_getAbarZbar(solnVec=solnVec,abar=abar,zbar=zbar)

  dens = solnVec(DENS_VAR)
  nion = zbar*dens*visc_navo / abar


#ifndef FLASH_3T
  call Driver_abortFlash("[Viscosity_fullState] Spitzer Viscosity only works in 3T")
#endif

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
     call Driver_abortFlash("[Viscosity_fullState] Spitzer Viscosity does not work with electrons")
#endif
  case(3)
#ifdef TRAD_VAR
     call Driver_abortFlash("[Viscosity_fullState] Spitzer Viscosity does not work with radiation")
#endif
  end select

#ifdef TION_VAR
  useTion = (tempToUse == TION_VAR)
  tionVar = TION_VAR
#else
  useTion = .FALSE.
  tionVar = TEMP_VAR
#endif
#ifdef TELE_VAR
  useTele = (tempToUse == TELE_VAR)
  teleVar = TELE_VAR
#else
  useTele = .FALSE.
  teleVar = TEMP_VAR
#endif

    if (VISC_useViscosity) then
       
        if(useTion) then
          ! Compute the ion viscoity:
          call visc_logLambdaII(solnVec(tionVar), solnVec(teleVar), nion, zbar, ll)
          dynamicViscLoc = cexp * sqrt(abar) *(solnVec(tionVar))**2.5 / (zbar**4 * ll) ! [cm*g/s]
          kinemViscLoc = dynamicViscLoc / solnVec(DENS_VAR) ! [cm^2/s]

       end if
    end if

#endif

  if(present(dynamicVisc)) dynamicVisc = dynamicViscLoc
  if(present(kinemVisc)) kinemVisc = kinemViscLoc
  


end subroutine Viscosity_fullState


