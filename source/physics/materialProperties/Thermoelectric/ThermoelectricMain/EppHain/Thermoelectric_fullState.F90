!!****f* source/physics/materialProperties/Thermoelectric/ThermoelectricMain/EppHain/Thermoelectric_fullState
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
!!  EppHain implementation for Thermoelectric tensor beta
!!  Only betaCross has been fully implemented
!!  Values are interpolated from Table IV from Epperlein & Haines, Phys. Fluids 29, 1029, 1986.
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
  use Thermoelectric_data
  use Eos_interface, ONLY: Eos_getAbarZbar
  use PlasmaState_interface, ONLY: PlasmaState_logLambda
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

  real :: xden, tele, tion, nele, mion, Bmag, abar, zbar, llee, llei, tau, omega, chi, &
          zfullFrac, z2fullFrac, zfull, z2full, zeff

  logical :: firstCallPar = .true., firstCallPerp = .true., firstCallNew = .true.

#ifdef FLASH_3T
  tele = solnVec(TELE_VAR)
  tion = solnVec(TION_VAR)
#else
  tele = solnVec(TEMP_VAR)
  tion = solnVec(TEMP_VAR)
#endif

  call Eos_getAbarZbar(solnVec=solnVec,abar=abar,zbar=zbar)
  xden = solnVec(DENS_VAR)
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

  !! tau here is equivalent to Braginskii
  tau = (3*sqrt(thel_mele)*(thel_boltz*tele)**1.5) / &
        (4*sqrt(2*PI) * llei * thel_qele**4 * zfull * nele)
  omega = thel_qele*Bmag / (thel_mele*thel_c)
  chi = omega*tau

  if (present(betaCross)) call thel_getEppHainCoeffs(zeff, chi, betaCross)

  if (present(betaPar)) then
     betaPar = 0.0
     if (thel_meshMe == MASTER_PE .and. firstCallPar) then
        write(6,*) 'WARNING: [Thermoelectric_fullState] EppHain Thermoelectric implementation does'
        write(6,*) '  not yet support parallel component of thermoelectric tensor (setting betaPar = 0).'
        write(6,*) '  Consider setting useCrossField to false, or using a different implementation.'
        firstCallPar = .false.
     endif
  endif

  if (present(betaPerp)) then
     betaPerp = 0.0
     if (thel_meshMe == MASTER_PE .and. firstCallPerp) then
        write(6,*) 'WARNING: [Thermoelectric_fullState] EppHain Thermoelectric implementation does'
        write(6,*) '  not yet support perpendicular component of thermoelectric tensor (setting betaPerp = 0).'
        write(6,*) '  Consider setting useCrossField to false, or using a different implementation.'
        firstCallPerp = .false.
     endif
  endif

  if (present(betaNew)) then
     betaNew = 0.0
     if (thel_meshMe == MASTER_PE .and. firstCallPar) then
        write(6,*) 'WARNING: [Thermoelectric_fullState] EppHain Thermoelectric implementation does'
        write(6,*) '  not support new component of thermoelectric tensor (setting betaNew = 0).'
        write(6,*) '  Consider using a different implementation.'
        firstCallNew = .false.
     endif
  endif

end subroutine Thermoelectric_fullState

