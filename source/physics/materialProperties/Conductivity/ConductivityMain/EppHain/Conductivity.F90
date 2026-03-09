!!****if* source/physics/materialProperties/Conductivity/ConductivityMain/EppHain/Conductivity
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
!! Computes the Epperlein-Haines electron conductivities for all materials,
!! including those with Z > 1. The specific equations used here all
!! come from Epperlein & Haines, Phys. Fluids 29, 1029, 1986.
!! For ion conductivites, Braginskii's approximations are used, which do
!! not work as well for all values of Z (especially very small Z).
!!
!!  Returns anisotropic thermal conductivities and/or diffusivity coefficients.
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
!!***

#include "Flash.h"
#include "constants.h"  

#ifdef FLASH_MULTISPECIES
#include "Multispecies.h"
#endif

subroutine Conductivity(solnVec,isochoricCond,diffCoeff,component)
  use cond_commonData, ONLY: cond_useConductivity, &
       cond_mele, cond_boltz, cond_qele
  use cond_commonData, ONLY: cond_navo, cond_c, cond_mUnit
  use Eos_interface, ONLY: Eos_getAbarZbar
  use cond_interface,ONLY: cond_getCv
  use Driver_interface,ONLY: Driver_abortFlash
  use PlasmaState_interface, ONLY: PlasmaState_logLambda, PlasmaState_tau
#ifdef FLASH_MULTISPECIES
  use Multispecies_interface, ONLY: Multispecies_getSumFrac
#else
  use Eos_data, ONLY : eos_singleSpeciesZ
#endif

  implicit none

  real,    target,   intent(IN) :: solnVec(NUNK_VARS)
  real,    OPTIONAL, intent(OUT)  :: diffCoeff(3)
  real,    OPTIONAL, intent(OUT)  :: isochoricCond(3)
  integer, OPTIONAL, intent(IN) :: component

  real :: parCondLoc, perpCondLoc, crossCondLoc, isochoricCondLoc(3), diffCoeffLoc(3)
  integer :: componentLoc, tempToUse

  real :: xtemp, xden, xmag
  real :: nele, nion, llee, llei, llii
  real :: abar, zbar
  real :: cv
  real :: mion
  real :: omega, tau, chi, delta
  logical :: useTion, useTele
  integer :: tionVar, teleVar
  real :: zfullFrac, z2fullFrac, zfull, z2full, zeff

  real :: g0, g0p, g1p, c0p, c1p, c2p, g0pp, g1pp, c0pp, c1pp, c2pp

  isochoricCondLoc(:) = 0.0
  diffCoeffLoc(:) = 0.0

  if (.not. (cond_mUnit == "NONE" .or. cond_mUnit == "none")) then
     call Driver_abortFlash("[Conductivity] EppHain conductivity coefficients &
        are only implemented with UnitSystem = 'none' ")
  endif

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
     call Driver_abortFlash("[Conductivity] EppHain conductivity does not work with radiation")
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

    if (cond_useConductivity) then
       call Eos_getAbarZbar(solnVec=solnVec,abar=abar,zbar=zbar)
       xden = solnVec(DENS_VAR)
       nele = zbar * xden * cond_navo / abar
       mion = abar / cond_navo
#ifdef MAGX_VAR
       xmag = sqrt(4.*PI*dot_product(solnVec(MAGX_VAR:MAGZ_VAR),solnVec(MAGX_VAR:MAGZ_VAR)))
#else
       xmag = 0.
#endif

#ifdef FLASH_MULTISPECIES
        !! These are "full" values (i.e., average atomic number, not ionization state)
        call Multispecies_getSumFrac(Z,zfullFrac,solnVec(SPECIES_BEGIN:SPECIES_END))
        zfull = abar*zfullFrac
#else
        zfull = eos_singleSpeciesZ 
#endif

       if(useTele .or. tempToUse == TEMP_VAR) then
          xtemp = solnVec(teleVar)

          call PlasmaState_logLambda(ELE_ELE, xtemp, xtemp, nele, mion, zbar, llee)
          call PlasmaState_logLambda(ELE_ION, xtemp, xtemp, nele, mion, zbar, llei)

#ifdef FLASH_MULTISPECIES
           call Multispecies_getSumFrac(Z2,z2fullFrac,solnVec(SPECIES_BEGIN:SPECIES_END))
           z2full = abar*z2fullFrac
#else
           z2full = zfull**2
#endif
          zeff = (z2full*llei) / (zfull*llee) 

          call cond_getEppHainCoeffs(zeff,g0,g0p,g1p,c0p,c1p,c2p,&
                                     g0pp,g1pp,c0pp,c1pp,c2pp)

          call PlasmaState_tau(ELE_ION, xtemp, llei, zbar, nele, tau)
          omega = cond_qele*xmag / (cond_mele*cond_c)
          chi = omega*tau

          parCondLoc = nele*cond_boltz**2*xtemp*tau / cond_mele * g0
          perpCondLoc = nele*cond_boltz**2*xtemp*tau / cond_mele * &
                        (g1p*chi + g0p) / (chi**3 + c2p*chi**2 + c1p*chi + c0p)
          crossCondLoc = nele*cond_boltz**2*xtemp*tau / cond_mele * &
                        chi*(g1pp*chi + g0pp) / (chi**3 + c2pp*chi**2 + c1pp*chi + c0pp)

          isochoricCondLoc(:) = (/ parCondLoc, perpCondLoc, crossCondLoc /)

          !! For testing purposes
          !!PRINT*, "ele TARG/CHAM =", solnVec(TARG_SPEC)/solnVec(CHAM_SPEC)
          !!PRINT*, "ele tau = ", tau
          !!PRINT*, "ele omega = ", omega
          !!PRINT*, "ele chi = ", chi
          !! isochoricCondLoc = (/ 2.e13, 5.e12, 0.0 /)

          if (present(diffCoeff)) then
             cv = cond_getCv(component=2,solnVec=solnVec)
             diffCoeffLoc(:) = isochoricCondLoc(:)/(xden*cv)
          end if

       elseif(useTion) then
          nion = nele / zbar
          xtemp = solnVec(tionVar)

          call PlasmaState_logLambda(ION_ION, solnVec(teleVar), xtemp, nele, mion, zbar, llii)

          call PlasmaState_tau(ION_ION, xtemp, llii, zbar, nion, tau, mion)
          omega = zfull*cond_qele*xmag / (mion*cond_c)
          chi = omega*tau
          delta = chi**4 + 2.7*chi**2 + (2.645/3.906)

          parCondLoc = nion*cond_boltz**2*xtemp*tau / mion * 3.906
          perpCondLoc = nion*cond_boltz**2*xtemp*tau / mion * &
                        (2*chi**2 + 2.645) / delta
          crossCondLoc = nion*cond_boltz**2*xtemp*tau / mion * &
                        chi*(2.5*chi**2 + 4.65) / delta

          isochoricCondLoc(:) = (/ parCondLoc, perpCondLoc, crossCondLoc /)

          !! For testing purposes
          !!PRINT*, "ion TARG/CHAM =", solnVec(TARG_SPEC)/solnVec(CHAM_SPEC)
          !!PRINT*, "zbar = ", zbar
          !!PRINT*, "ion tau = ", tau
          !!PRINT*, "ion omega = ", omega
          !!PRINT*, "ion chi = ", chi
          !! isochoricCondLoc = (/ 2.e13, 5.e12, 0.0 /)

          if (present(diffCoeff)) then
             cv = cond_getCv(component=1,solnVec=solnVec)
             diffCoeffLoc(:) = isochoricCondLoc(:)/(xden*cv)
          end if
       end if
    end if

#endif

  if(present(isochoricCond)) isochoricCond(:) = isochoricCondLoc(:)
  if(present(diffCoeff)) diffCoeff(:) = diffCoeffLoc(:)

end subroutine Conductivity
