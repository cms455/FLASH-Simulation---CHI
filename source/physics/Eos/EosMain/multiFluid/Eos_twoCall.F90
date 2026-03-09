
subroutine Eos_twoCall(mode, vecLen, eosData, presA, presB, massFrac, mask, vecBegin,vecEnd, diagFlag)

    !==============================================================================
    use Driver_interface, ONLY : Driver_abortFlash
    use Eos_data, ONLY : eos_meshMe, eos_type, eos_gamma, eos_mfGamma, eos_mfSpeciesA, & 
                         eos_mfSpeciesZ, eos_singleSpeciesA, eos_singleSpeciesZ
    use eos_idealGammaData, ONLY: eos_gammam1
    use eos_localInterface, ONLY : eos_idealGamma, eos_mgamma, eos_helmholtz,&
        eos_tabulated, eos_nuclear
    use Eos_interface, ONLY: Eos, Eos_call
    implicit none
#include "constants.h"
#include "Eos.h"
#include "Flash.h"
    integer, INTENT(in) :: mode, vecLen
    real,INTENT(inout), dimension(EOS_NUM*vecLen) :: eosData 
    logical, optional, INTENT(in),target,dimension(EOS_VARS+1:EOS_NUM) :: mask
    real, optional, INTENT(in),dimension(NSPECIES*vecLen)    :: massFrac
    integer,optional,INTENT(in) :: vecBegin,vecEnd
    integer, optional, INTENT(out)    :: diagFlag
    real, dimension(vecLen), intent(OUT) :: presA, presB
    logical :: pMassFrac_and_mask, pMassFrac, pMask

    real, dimension(EOS_NUM*vecLen) :: eosSingleData
    real :: delfA, delfB, pA, pB, gA, gB, fA, fB, Pavg, eA, eB, Pavg2, eold, smallFrac
    real :: rhoA, rhoB, rhoT
    integer :: ilo, ihi, n, num, iter
    integer :: pres, dens, temp, eint, gamc, abar, zbar
    integer :: densA, tempA, eintA, gamcA, fracA
    integer :: densB, tempB, eintB, gamcB, fracB
    integer :: tempIon, eintIon, presIon
    integer :: tempEle, eintEle, presEle
    integer :: tempRad, eintRad, presRad

    smallFrac = 1.e-8
    if (present(vecBegin)) then
      ilo = vecBegin
    else
      ilo = 1
    end if
    if (present(vecEnd)) then
      ihi = vecEnd
    else
      ihi = vecLen
    end if

    !this is only for ideal gamma law eos. Additional work will need to be done
    !in order to provide infrastructure for extened eos types


    pres = (EOS_PRES-1)*vecLen
    dens = (EOS_DENS-1)*vecLen
    temp = (EOS_TEMP-1)*vecLen !is there a reason to track temp for each fluid component? yes, for dens_temp mode eos calls the two components *could* be at different temperatures
                               ! question is if it is worth
    eint = (EOS_EINT-1)*vecLen
    gamc = (EOS_GAMC-1)*vecLen
    abar = (EOS_ABAR-1)*vecLen
    zbar = (EOS_ZBAR-1)*vecLen
#if N_EOS_TEMP > 1
    tempIon = (EOS_TEMPION-1)*vecLen
    tempEle = (EOS_TEMPELE-1)*vecLen
    tempRad = (EOS_TEMPRAD-1)*vecLen
    eintIon = (EOS_EINTION-1)*vecLen
    eintEle = (EOS_EINTELE-1)*vecLen
    eintRad = (EOS_EINTRAD-1)*vecLen
    presIon = (EOS_PRESION-1)*vecLen
    presEle = (EOS_PRESELE-1)*vecLen
    presRad = (EOS_PRESRAD-1)*vecLen
#endif

    !let's begin w/ fluid A
    densA = (EOS_MFA_DENS-1)*vecLen
    eintA = (EOS_MFA_EINT-1)*vecLen
    fracA = (EOS_MFA_FRAC-1)*vecLen
    gamcA = (EOS_MFA_GAMC-1)*vecLen
    tempA = (EOS_MFA_TEMP-1)*vecLen

    densB = (EOS_MFB_DENS-1)*vecLen
    eintB = (EOS_MFB_EINT-1)*vecLen
    fracB = (EOS_MFB_FRAC-1)*vecLen
    gamcB = (EOS_MFB_GAMC-1)*vecLen
    tempB = (EOS_MFB_TEMP-1)*vecLen

    !begin by calling single fluid EOS on species A
    eosSingleData(dens+ilo:dens+ihi) = eosData(densA+ilo:densA+ihi)
    eosSingleData(eint+ilo:eint+ihi) = eosData(eintA+ilo:eintA+ihi)
    eosSingleData(gamc+ilo:gamc+ihi) = eosData(gamcA+ilo:gamcA+ihi)
    eosSingleData(temp+ilo:temp+ihi) = eosData(tempA+ilo:tempA+ihi)
    eosSingleData(pres+ilo:pres+ihi) = eosData(pres +ilo:pres+ihi)
#if N_EOS_TEMP > 1
    eosSingleData(tempIon+ilo:tempIon+ihi) = eosData(tempIon+ilo:tempIon+ihi)
    eosSingleData(tempEle+ilo:tempEle+ihi) = eosData(tempEle+ilo:tempEle+ihi)
    eosSingleData(tempRad+ilo:tempRad+ihi) = eosData(tempRad+ilo:tempRad+ihi)
#endif
#ifdef FLASH_EOS_GAMMA
    eos_gamma = eos_mfGamma(FLUIDA)
    eos_gammam1 = 1./(eos_gamma - 1.)
    eos_singleSpeciesA = eos_mfSpeciesA(FLUIDA)
    eos_singleSpeciesZ = eos_mfSpeciesZ(FLUIDA)
#endif
    call Eos_call(mode, vecLen, eosSingleData, massFrac, mask, vecBegin,vecEnd, diagFlag)
    !copy new fluid A quantities back into eosData
    eosData(pres+ilo:pres+ihi)= eosSingleData(pres+ilo:pres+ihi)
    eosData(densA+ilo:densA+ihi)= eosSingleData(dens+ilo:dens+ihi)
    eosData(eintA+ilo:eintA+ihi)= eosSingleData(eint+ilo:eint+ihi)
    eosData(gamcA+ilo:gamcA+ihi)= eosSingleData(gamc+ilo:gamc+ihi)
    eosData(tempA+ilo:tempA+ihi)= eosSingleData(temp+ilo:temp+ihi)
    presA(ilo:ihi)              = eosSingleData(pres+ilo:pres+ihi)
#if N_EOS_TEMP > 1
#endif

      !Now move on to fluid B

    eosSingleData(dens+ilo:dens+ihi) = eosData(densB+ilo:densB+ihi)
    eosSingleData(eint+ilo:eint+ihi) = eosData(eintB+ilo:eintB+ihi)
    eosSingleData(gamc+ilo:gamc+ihi) = eosData(gamcB+ilo:gamcB+ihi)
    eosSingleData(temp+ilo:temp+ihi) = eosData(tempB+ilo:tempB+ihi)
    eosSingleData(pres+ilo:pres+ihi) = eosData(pres +ilo:pres+ihi)
#ifdef FLASH_EOS_GAMMA
    eos_gamma = eos_mfGamma(FLUIDB)
    eos_gammam1 = 1./(eos_gamma - 1.)
    eos_singleSpeciesA = eos_mfSpeciesA(FLUIDB)
    eos_singleSpeciesZ = eos_mfSpeciesZ(FLUIDB)
#endif
    call Eos_call(mode, vecLen, eosSingleData, massFrac, mask, vecBegin,vecEnd, diagFlag)
    !copy new fluid B quantities back into eosData
    eosData(densB+ilo:densB+ihi)= eosSingleData(dens+ilo:dens+ihi)
    eosData(eintB+ilo:eintB+ihi)= eosSingleData(eint+ilo:eint+ihi)
    eosData(gamcB+ilo:gamcB+ihi)= eosSingleData(gamc+ilo:gamc+ihi)
    eosData(tempB+ilo:tempB+ihi)= eosSingleData(temp+ilo:temp+ihi)
    presB(ilo:ihi)              = eosSingleData(pres+ilo:pres+ihi)

    ! do n = ilo, ihi
    !     print *, presA(n), presB(n), eosSingleData(pres+n)
    ! enddo

end subroutine Eos_twoCall