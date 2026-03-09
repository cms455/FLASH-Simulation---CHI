!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/DaviesWen/res_davieswen
!!
!! NAME
!!  res_davieswen
!!
!! SYNOPSIS
!!  call res_davieswen(real(in)    :: solnVec(NUNK_VARS),
!!                    real(out)   :: resPar,
!!           OPTIONAL,real(out)   :: resPerp,
!!           OPTIONAL,real(out)   :: resCross)
!!
!! DESCRIPTION
!!
!! Computes the DaviesWen electron Magnetic Resistivities for all materials,
!! including those with Z > 1. The expressions used here comes from
!! Davies, Wen, Ji & Held, Physics of Plasmas 28, 012305, 2021.
!!
!!  Returns Magnetic Resistivity, parallel, perpendicular, and cross components.
!!
!! ARGUMENTS
!!
!!   solnVec  :   solution state, a vector from UNK with all variables
!!   resPar   :   parallel component of Magnetic Resistivity
!!   resPerp :    perpendicular component of Magnetic Resistivity
!!   resCross :   cross component of Magnetic Resistivity
!!
!!***

#include "Flash.h"
#include "constants.h"  

#ifdef FLASH_MULTISPECIES
#include "Multispecies.h"
#endif

subroutine res_davieswen(solnVec,resPar, resPerp, resCross)
#ifdef RES_UNITTEST
  use MagneticResistivity_data, ONLY : res_dw_z, res_dw_chi
#endif
  use MagneticResistivity_data, ONLY: res_dw_mele, res_dw_qele, res_dw_navo, res_dw_speedlt
  use MagneticResistivity_data, ONLY: res_unit
  use MagneticResistivity_data, ONLY: res_maxRes, res_dw_addAnomRes, res_dw_anomCoef, &
       res_vacSpecVar, res_vacDens, res_vacRes, res_vacFrac
  use Eos_interface, ONLY: Eos_getAbarZbar
  use Driver_interface,ONLY: Driver_abortFlash

  use PlasmaState_interface, ONLY: PlasmaState_logLambda, PlasmaState_tau

#ifdef FLASH_MULTISPECIES
  use Multispecies_interface, ONLY: Multispecies_getSumFrac
#else
  use Eos_data, ONLY : eos_singleSpeciesZ
#endif

  implicit none

  real, intent(in)  :: solnVec(NUNK_VARS)
  real, intent(out) :: resPar
  real, OPTIONAL, intent(out) :: resPerp
  real, OPTIONAL, intent(out) :: resCross

  real :: dens, tele, tion, xmag, nele, nion, mion
  real :: abar, zbar, llee, llei
  real :: zfullFrac, z2fullFrac, zfull, z2full, zeff
  real :: etaPar, etaPerp, etaCross, resPerpLoc, resCrossLoc

  real :: omega, tau, chi
  real :: a0, a1, a2, a3, a4, a5, delta
  real, parameter :: tiny = 1.e-32  !! used to avoid divide by zero when B = 0
  real :: anomRes
  logical :: addedVacRes

#ifndef MAGP_VAR
  call Driver_abortFlash("[res_davieswen] DaviesWen resistivity only works in MHD")
#endif

  dens = solnVec(DENS_VAR)

#ifdef FLASH_3T
  tele = solnVec(TELE_VAR)
  tion = solnVec(TION_VAR)
#else
  tele = solnVec(TEMP_VAR)
  tion = solnVec(TEMP_VAR)
#endif

  xmag = sqrt(4.*PI*dot_product(solnVec(MAGX_VAR:MAGZ_VAR),solnVec(MAGX_VAR:MAGZ_VAR)))

  call Eos_getAbarZbar(solnVec=solnVec,abar=abar,zbar=zbar)
  nion = dens * res_dw_navo / abar
  nele = zbar * nion
  mion = abar / res_dw_navo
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

if (present(resPerp) .or. present(resCross)) then
  call PlasmaState_tau(ELE_ION, tele, llei, zbar, nion, tau)
  omega = res_dw_qele*xmag / (res_dw_mele*res_dw_speedlt)
  chi = omega*tau

#ifdef RES_UNITTEST
  zeff = res_dw_z
  chi = res_dw_chi
#endif
end if
  
  !! etaPar
  etaPar = 1. - zeff/(1.42*zeff - 0.065*zeff**(2./3.) + 0.352*zeff**(1./3.) + 0.32)
  resPar = etaPar*res_dw_mele*res_dw_speedlt**2/(4*PI*res_dw_qele**2*nele*tau)

  !! etaPerp
  if (present(resPerp)) then
     a0 = 0.331*zeff**(5./3.) - 1.24*zeff**(4./3.) + 2.54*zeff + 0.4
     if (etaPar == 1.0) then
        a1 = 0.
     else
        a1 = 1.46*zeff**(5./3.) / (1. - etaPar)
     endif
     a2 = zeff**(4./3.)*(-0.114*zeff**(1./3.) + 0.013)
     delta = zeff**(5./3.)*chi**(5./3.) + a2*chi**(4./3.) + a1*chi + a0
     etaPerp = 1. - (1.46*zeff**(5./3.)*chi + a0*(1.-etaPar))/ delta
     resPerpLoc = etaPerp*res_dw_mele*res_dw_speedlt**2/(4*PI*res_dw_qele**2*nele*tau)
  end if

  if (present(resCross)) then
     !! etaCross
     !! note that this is really etaCross/chi
     a0 = 0.0759*zeff**(8./3.) + 0.897*zeff**2 + 2.06*zeff + 1.06 
     a1 = zeff*(2.18*zeff**(5./3.) + 5.31*zeff + 3.73)
     a2 = zeff**(5./3.)*(7.41*zeff + 1.11*zeff**(2./3.) - 1.17)
     a3 = zeff**2*(3.89*zeff**(2./3.) - 4.51*zeff**(1./3.) + 6.76)
     a4 = zeff**(7./3.)*(2.26*zeff**(1./3.) + 0.281)
     a5 = 1.18*zeff**(5./3.) - 1.03*zeff**(4./3.) + 3.6*zeff + 1.32
     delta = zeff**(8./3.)*chi**(8./3.) + a4*chi**(7./3.) + a3*chi**2 + a2*chi**(5./3.) + a1*chi + a0
     etaCross = zeff**(5./3.)*(2.53*zeff*chi + a0/a5) / delta
     resCrossLoc = etaCross*res_dw_mele*res_dw_speedlt**2/(4*PI*res_dw_qele**2*nele*tau)
  end if

  !! FOR CGS--> SI unit conversion
  if (res_unit == "SI" .or. res_unit == "si" ) then
     resPar  = resPar *1.0e-4
     if (present(resPerp)) resPerpLoc = resPerpLoc*1.0e-4
     if (present(resCross)) resCrossLoc = resCrossLoc*1.0e-4
  end if
  
  !! use vacuum resistivity
  addedVacRes = .false.
  if (dens <= res_vacDens) then
     if (res_vacSpecVar /= NONEXISTENT) then
        if (solnVec(res_vacSpecVar) > res_vacFrac) then
           resPar = res_vacRes
           resPerpLoc = res_vacRes
           resCrossLoc = res_vacRes
           addedVacRes = .true.
        end if
     else
        resPar = res_vacRes
        resPerpLoc = res_vacRes
        resCrossLoc = res_vacRes
        addedVacRes = .true.
     end if
  end if

  !! Add anomalous resistivity, unless we've already added anomalous
  !! vacuum resistivity. This equation is from MACH2 user guide, which
  !! is given in SI. Unit conversion and defaults are built-in here.
  if (.not.(addedVacRes) .and. res_dw_addAnomRes) then
     zfull = max(zfull, 1.0)  !! should never be < 1.0
     anomRes = res_dw_anomCoef*8.1669e6*sqrt(abar/(dens*1.e3*zfull))/(4.*PI)
     resPar = resPar + anomRes
     resPerpLoc = resPerpLoc + anomRes
     resCrossLoc = resCrossLoc + anomRes
  end if

  !! cap resPar to avoid unphysically cold regions
  resPar = min(resPar, res_maxRes)

  if (present(resPerp)) then
    resPerp = resPerpLoc
    resPerp = min(resPerp, res_maxRes) ! cap resPerp to avoid unphysically cold regions
  end if

  if (present(resCross)) then
    resCross = resCrossLoc
    resCross = min(resCross, res_maxRes) ! cap resCross to avoid unphysically cold regions
  end if

#ifdef RES_UNITTEST
  !! return unitless coefficients
  resPar = etaPar
  resPerp = etaPerp
  resCross = etaCross*chi
#endif

end subroutine res_davieswen
