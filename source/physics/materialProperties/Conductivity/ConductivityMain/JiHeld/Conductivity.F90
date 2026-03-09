!!****if* source/physics/materialProperties/Conductivity/ConductivityMain/JiHeld/Conductivity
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
!! Computes the Ji-Held electron and ion conductivities for all materials,
!! with arbitrary Z. The specific equations used here all
!! come from Ji & Held, Phys. Plasmas 20, 042144, 2013.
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
#ifdef COND_UNITTEST
  use Conductivity_data, ONLY : cond_z, cond_chi
#endif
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

  real, pointer :: massfrac(:)

  real :: parCondLoc, perpCondLoc, crossCondLoc, isochoricCondLoc(3), diffCoeffLoc(3)
  integer :: componentLoc, tempToUse

  real :: xtemp, xden, xmag
  real :: nele, nion, llee, llei, llii
  real :: abar, zbar
  real :: cv
  real :: mion
  real :: omega, tau, chi
  logical :: useTion, useTele
  integer :: tionVar, teleVar
  real :: zfullFrac, z2fullFrac, zfull, z2full, zeff

  real :: k0, k1, k2, k3, k4, k5, kap0, kap1, kap2, kap3, kap4, &
              kappar, kapperp, kapcross
  real :: mu, theta, zeta, deltapar, deltaperp

  isochoricCondLoc(:) = 0.0
  diffCoeffLoc(:) = 0.0

  if (.not. (cond_mUnit == "NONE" .or. cond_mUnit == "none")) then
     call Driver_abortFlash("[Conductivity] JiHeld conductivity coefficients &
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
     call Driver_abortFlash("[Conductivity] JiHeld conductivity does not work with radiation")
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
       nion = xden * cond_navo / abar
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
       call Multispecies_getSumFrac(Z2,z2fullFrac,solnVec(SPECIES_BEGIN:SPECIES_END))
       z2full = abar*z2fullFrac
#else
       zfull = eos_singleSpeciesZ 
       z2full = zfull**2
#endif

       if(useTele .or. tempToUse == TEMP_VAR) then
          xtemp = solnVec(teleVar)

          call PlasmaState_logLambda(ELE_ELE, xtemp, solnVec(tionVar), nele, mion, zbar, llee)
          call PlasmaState_logLambda(ELE_ION, xtemp, solnVec(tionVar), nele, mion, zbar, llei)

          zeff = (z2full*llei) / (zfull*llee) 

          !! Same as Braginskii, but mulitplied by effective Z
          call PlasmaState_tau(ELE_ION, xtemp, llei, zbar, nion, tau)
          tau = tau*zeff
          omega = cond_qele*xmag / (cond_mele*cond_c)
          chi = omega*tau

#ifdef COND_UNITTEST
          zeff = cond_z
          chi = cond_chi
#endif

          kap0 = (9.91*zeff**3 + 75.3*zeff**2 + 518.*zeff + 333.) / &
                 (1000.)
          kap1 = (0.211*zeff**3 + 12.7*zeff**2 + 48.4*zeff + 6.45) / &
                 (zeff + 57.1)
          kap2 = (0.932*zeff**(7./3.) + 0.135*zeff**2 + 12.3*zeff + 8.77) / &
                 (zeff + 4.84)
          kap3 = (0.246*zeff**3 + 2.65*zeff**2 - 92.8*zeff - 1.96) / &
                 (zeff**2 + 19.9*zeff + 35.3)
          kap4 = (2.76*zeff**(5./3.) - 0.836*zeff**(2./3.) - 0.0611) / &
                 (zeff - 0.214)

          k0 = (0.0396*zeff**3 + 46.3*zeff + 176.) / &
               (1000.)
          k1 = (15.4*zeff**3 + 188.*zeff**2 + 240.*zeff + 35.3) / &
               (1000.*zeff + 397.)
          k2 = (-0.159*zeff**2 - 12.5*zeff + 34.1) / &
               (zeff**(2./3.) + 0.741*zeff**(1./3.) + 31.0)
          k3 = (0.431*zeff**2 + 3.69*zeff + 0.0314) / &
               (zeff + 3.62)
          k4 = (0.0258*zeff**2 - 1.63*zeff + 0.711) / &
               (zeff**(4./3.) + 4.36*zeff**(2./3.) + 2.75)
          k5 = (zeff**3 + 11.9*zeff**2 + 28.8*zeff + 9.07) / &
               (173.*zeff + 133.)

          kappar = (13.5*zeff**2 + 54.4*zeff + 25.2) / &
                   (zeff**3 + 8.35*zeff**2 + 15.2*zeff + 4.51) 
          kapperp = ((3.25*zeff + sqrt(2.))*chi + kap0*kappar) / &
                    (chi**3 + kap4*chi**(7./3.) + kap3*chi**2 + kap2*chi**(5./3.) + kap1*chi + kap0)
          kapcross = chi*(2.5*chi + k0/k5) / &
                    (chi**3 + k4*chi**(7./3.) + k3*chi**2 + k2*chi**(5./3.) + k1*chi + k0)

          parCondLoc = nele*cond_boltz**2*xtemp*tau / cond_mele * kappar
          perpCondLoc = nele*cond_boltz**2*xtemp*tau / cond_mele * kapperp
          crossCondLoc = nele*cond_boltz**2*xtemp*tau / cond_mele * kapcross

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
          xtemp = solnVec(tionVar)

          mu = cond_mele / mion
          theta = solnVec(teleVar) / xtemp
          zeff = z2full / zfull 
          zeta = sqrt(mu/theta) / zeff

          call PlasmaState_logLambda(ION_ION, solnVec(teleVar), xtemp, nele, mion, zbar, llii)

          !! tau here is equivalent to Braginskii, except divided by sqrt(2) 
          call PlasmaState_tau(ION_ION, xtemp, llii, zbar, nion, tau, mion)
          tau = tau/sqrt(2.)
          omega = zbar*cond_qele*xmag / (mion*cond_c)
          chi = omega*tau

#ifdef COND_UNITTEST
          zeta = cond_z
          chi = cond_chi
#endif

          deltapar = 1. + 26.9*zeta + 187.5*zeta**2 + 346.9*zeta**3
          deltaperp = chi**6 + (3.635 + 29.15*zeta + 83.*zeta**2)*chi**4 + &
                      (1.395 + 35.64*zeta + 344.9*zeta**2 + 1345.*zeta**3 + 1891.*zeta**4)*chi**2 + &
                      0.09163*deltapar**2

          kappar = (5.586 + 101.7*zeta + 289.1*zeta**2) / &
                   (deltapar)
          kapperp = ((sqrt(2.) + 7.5*zeta)*chi**4 + &
                     (3.841 + 57.59*zeta + 297.8*zeta**2 + 555.*zeta**3)*chi**2 + &
                     0.09163*kappar*deltapar**2) / &
                    (deltaperp)
          kapcross = chi*(2.5*chi**4 + (7.963 + 64.4*zeta + 185.*zeta**2)*chi**2 + &
                          1.344 + 44.54*zeta + 511.9*zeta**2 + 2155.*zeta**3 + 3063.*zeta**4) / &
                     (deltaperp)

          parCondLoc = nion*cond_boltz**2*xtemp*tau / mion * kappar
          perpCondLoc = nion*cond_boltz**2*xtemp*tau / mion * kapperp
          crossCondLoc = nion*cond_boltz**2*xtemp*tau / mion * kapcross

          isochoricCondLoc(:) = (/ parCondLoc, perpCondLoc, crossCondLoc /)


          !! For testing purposes
          !!PRINT*, "ion TARG/CHAM =", solnVec(TARG_SPEC)/solnVec(CHAM_SPEC)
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

#ifdef COND_UNITTEST
  !! return unitless coefficients
  isochoricCondLoc = (/ kappar, kapperp, kapcross /) 
#endif

  if(present(isochoricCond)) isochoricCond(:) = isochoricCondLoc(:)
  if(present(diffCoeff)) diffCoeff(:) = diffCoeffLoc(:)

end subroutine Conductivity
