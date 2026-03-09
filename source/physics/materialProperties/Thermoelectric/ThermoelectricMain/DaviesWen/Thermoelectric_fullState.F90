!!****f* source/physics/materialProperties/Thermoelectric/ThermoelectricMain/DaviesWen/Thermoelectric_fullState
!!
!! NAME
!!  Thermoelectric_fullState
!!
!! SYNOPSIS
!!  call Thermoelectric_fullState(real(in)    :: solnVec(NUNK_VARS),
!!                            OPTIONAL,real(out)   :: betaPar,
!!                            OPTIONAL,real(out)   :: betaPerp,
!!                            OPTIONAL,real(out)   :: betaCross
!!                            OPTIONAL,real(out)   :: betaNew)
!!
!! DESCRIPTION
!!
!!  DaviesWen implementation for Thermoelectric tensor beta
!!  All components have been fully implemented
!!  Values are from fits in Appendix of Davies, Wen, Ji & Held, 2020.
!!
!!
!! ARGUMENTS
!!
!!   solnVec   :   solution state, a vector from UNK with all variables
!!   betaPar   :   parallel component of Thermoelectric tensor
!!   betaPerp  :   perpendicular component of Thermoelectric tensor
!!   betaCross :   cross component of Thermoelectric tensor
!!   betaNew   :   new component of Thermoelectric tensor (can replace
!!                   betaPar-betaPerp in some cases)
!!
!!***

#include "Flash.h"
#include "constants.h"  

#ifdef FLASH_MULTISPECIES
#include "Multispecies.h"
#endif

subroutine Thermoelectric_fullState(solnVec, betaPar, betaPerp, betaCross, betaNew)
#ifdef THEL_UNITTEST
  use Thermoelectric_data, ONLY: thel_z, thel_chi
#endif
  use Thermoelectric_data
  use Eos_interface, ONLY: Eos_getAbarZbar
  use PlasmaState_interface, ONLY: PlasmaState_logLambda, PlasmaState_tau
#ifdef FLASH_MULTISPECIES
  use Multispecies_interface, ONLY: Multispecies_getSumFrac
#else
  use Eos_data, ONLY : eos_singleSpeciesZ
#endif
  implicit none

  real, intent(in)  :: solnVec(NUNK_VARS)
  real, OPTIONAL, intent(out) :: betaPar
  real, OPTIONAL, intent(out) :: betaPerp
  real, OPTIONAL, intent(out) :: betaCross
  real, OPTIONAL, intent(out) :: betaNew

  real :: xden, tele, tion, nele, nion, mion, Bmag, abar, zbar, &
          zfullFrac, z2fullFrac, zfull, z2full, zeff, &
          llee, llei, tau, omega, chi, betaParLoc
  real, parameter :: tiny = 1.e-99  !! used to avoid divide by zero when B = 0

  real :: a0, a1, a2, a3, a4, a5, delta
  real :: b0, b1, b2, b3, b4

#ifdef FLASH_3T
  tele = solnVec(TELE_VAR)
  tion = solnVec(TION_VAR)
#else
  tele = solnVec(TEMP_VAR)
  tion = solnVec(TEMP_VAR)
#endif

  call Eos_getAbarZbar(solnVec=solnVec,abar=abar,zbar=zbar)
  xden = solnVec(DENS_VAR)
  nion = xden * thel_navo / abar
  nele = zbar * xden * thel_navo / abar
  mion = abar / thel_navo
  Bmag = sqrt(4.*PI*dot_product(solnVec(MAGX_VAR:MAGZ_VAR),solnVec(MAGX_VAR:MAGZ_VAR)))

  call PlasmaState_logLambda(ELE_ELE, tele, tion, nele, mion, zbar, llee)
  call PlasmaState_logLambda(ELE_ION, tele, tion, nele, mion, zbar, llei)

  !! "effective" Z as defined by DaviesWen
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
  zeff = (z2full*llei)/(zfull*llee)

  call PlasmaState_tau(ELE_ION, tele, llei, zbar, nion, tau)
  omega = thel_qele*Bmag / (thel_mele*thel_c)
  chi = omega*tau

#ifdef THEL_UNITTEST
  zeff = thel_z
  chi = thel_chi
#endif

  betaParLoc = 1.5*zeff / (zeff - 0.115*zeff**(2./3.) + 0.858*zeff**(1./3.) + 0.401)

  if (present(betaPar)) then
     betaPar = betaParLoc
  endif

  if (present(betaPerp)) then
     a0 = 0.288*zeff**(8./3.) + 1.75*zeff**2 + 5.09*zeff - 0.322
     a1 = 6.33*zeff**(8./3.) / betaParLoc
     a2 = zeff**(5./3.)*(9.4*zeff + 5.42*zeff**(2./3.) - 9.67*zeff**(1./3.) + 3.06)
     a3 = zeff**2*(2.62*zeff**(2./3.) + 0.704*zeff**(1./3.) - 0.264)
     a4 = zeff**(7./3.)*(2.58*zeff**(1./3.) + 0.262)
     delta = zeff**(8./3.)*chi**(8./3.) + a4*chi**(7./3.) + a3*chi**2 + a2*chi**(5./3.) + a1*chi + a0
     betaPerp = (6.33*zeff**(8./3.)*chi + a0*betaParLoc) / delta
  endif

  !! This here is really betaCross/chi
  if (present(betaCross)) then
     a0 = 0.00687*zeff**3 + 0.0782*zeff**2 + 0.623*zeff + 0.366
     a1 = zeff*(0.134*zeff**2 + 0.977*zeff + 0.17)
     a2 = zeff**(5./3.)*(0.689*zeff**(4./3.) - 0.377*zeff**(2./3.) + 3.94*zeff**(1./3) + 0.644)
     a3 = zeff**2*(-0.109*zeff + 1.33*zeff**(2./3.) - 3.8*zeff**(1./3.) + 0.289)
     a4 = zeff**(7./3.)*(2.46*zeff**(2./3.) + 0.522)
     a5 = 0.102*zeff**2 + 0.746*zeff + 0.072*zeff**(1./3.) + 0.211
     delta = zeff**3*chi**3 + a4*chi**(7./3.) + a3*chi**2 + a2*chi**(5./3.) + a1*chi + a0
     betaCross = zeff**2*(1.5*zeff*chi + a0/a5) / delta
#ifdef THEL_UNITTEST
     betaCross = betaCross*chi
#endif
  endif

  if (present(betaNew)) then
     !! betaNew should only be used for zeff > 1
     a0 = 0.69961
     a1 = 1.4982
     a2 = 0.34101
     a3 = 0.92882 
     b0 = (a0 + a1*a2*(zeff - 1.)**a3) / (1. + a2*(zeff-1.)**a3)

     a0 = -0.58266
     a1 = -0.0054807
     a2 = 1.0104
     a3 = 0.69114
     b1 = (a0 + a1*a2*(zeff - 1.)**a3) / (1. + a2*(zeff-1.)**a3)

     a0 = 2.1368
     a1 = 0.35425
     a2 = 1.1035
     a3 = 0.79288
     b2 = (a0 + a1*a2*(zeff - 1.)**a3) / (1. + a2*(zeff-1.)**a3)

     a0 = -1.0113
     a1 = -0.087198
     a2 = 1.5215
     a3 = 0.81865
     b3 = (a0 + a1*a2*(zeff - 1.)**a3) / (1. + a2*(zeff-1.)**a3)

     a0 = 0.46702
     a1 = 0.011953
     a2 = 1.9792
     a3 = 1.1120
     b4 = (a0 + a1*a2*(zeff - 1.)**a3) / (1. + a2*(zeff-1.)**a3)

     betaNew = b0*chi / (chi**2 + b1*chi**(4./3) + b2*chi + b3*chi**(2./3.) + b4)
  endif

end subroutine Thermoelectric_fullState

