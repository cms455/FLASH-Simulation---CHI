!!****if* source/physics/Eos/EosMain/multiFluid/Eos
subroutine Eos_vof(mode, vecLen, eosData, massFrac, mask, vecBegin,vecEnd, diagFlag)

    !==============================================================================
    use Driver_interface, ONLY : Driver_abortFlash
    use Eos_data, ONLY : eos_meshMe, eos_type, eos_gamma, eos_mfGamma, eos_mfSpeciesA, & 
                         eos_mfSpeciesZ, eos_singleSpeciesA, eos_singleSpeciesZ, eos_navo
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
    logical :: pMassFrac_and_mask, pMassFrac, pMask

    real, dimension(EOS_NUM*vecLen) :: eosSingleData
    real, dimension(EOS_NUM) :: eosCellData
    real, dimension(vecLen) :: presA, presB
    real, dimension(1) :: dmyA, dmyB
    real :: delfA, delfB, pA, pB, gA, gB, fA, fB, Pavg, eA, eB, Pavg2, eold, smallFrac
    real :: rhoA, rhoB, rhoT, nA, nB, temperature
    integer :: ilo, ihi, n, num, iter
    integer :: pres, dens, temp, eint, gamc, abar, zbar
    integer :: densA, tempA, eintA, gamcA, fracA
    integer :: densB, tempB, eintB, gamcB, fracB
    integer :: tempIon, eintIon, presIon
    integer :: tempEle, eintEle, presEle
    integer :: tempRad, eintRad, presRad
    integer :: cellMode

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
#if N_EOS_TEMP > 1
    cellMode = MODE_DENS_PRES_ALL
#else
    cellMode = MODE_DENS_PRES
#endif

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

    do num = 1, 1
      call Eos_twoCall(mode, vecLen, eosData, presA, presB, massFrac, mask, vecBegin,vecEnd, diagFlag)
      !begin by calling single fluid EOS on species A
!       eosSingleData(dens+ilo:dens+ihi) = eosData(densA+ilo:densA+ihi)
!       eosSingleData(eint+ilo:eint+ihi) = eosData(eintA+ilo:eintA+ihi)
!       eosSingleData(gamc+ilo:gamc+ihi) = eosData(gamcA+ilo:gamcA+ihi)
!       eosSingleData(temp+ilo:temp+ihi) = eosData(tempA+ilo:temp+ihi)
! #if N_EOS_TEMP > 1
!       eosSingleData(tempIon+ilo:tempIon+ihi) = eosData(tempIon+ilo:tempIon+ihi)
!       eosSingleData(tempEle+ilo:tempEle+ihi) = eosData(tempEle+ilo:tempEle+ihi)
!       eosSingleData(tempRad+ilo:tempRad+ihi) = eosData(tempRad+ilo:tempRad+ihi)
! #endif
! #ifdef FLASH_EOS_GAMMA
!       eos_gamma = eos_mfGamma(FLUIDA)
!       eos_gammam1 = 1./(eos_gamma - 1.)
!       eos_singleSpeciesA = eos_mfSpeciesA(FLUIDA)
!       eos_singleSpeciesZ = eos_mfSpeciesZ(FLUIDA)
! #endif
!       call Eos_call(mode, vecLen, eosSingleData, massFrac, mask, vecBegin,vecEnd, diagFlag)
!       !copy new fluid A quantities back into eosData
!       eosData(pres+ilo:pres+ihi)= eosSingleData(pres+ilo:pres+ihi)
!       eosData(densA+ilo:densA+ihi)= eosSingleData(dens+ilo:dens+ihi)
!       eosData(eintA+ilo:eintA+ihi)= eosSingleData(eint+ilo:eint+ihi)
!       eosData(gamcA+ilo:gamcA+ihi)= eosSingleData(gamc+ilo:gamc+ihi)
!       eosData(tempA+ilo:tempA+ihi)= eosSingleData(temp+ilo:temp+ihi)
! #if N_EOS_TEMP > 1
! #endif

!       !Now move on to fluid B

!       eosSingleData(dens+ilo:dens+ihi) = eosData(densB+ilo:densB+ihi)
!       eosSingleData(eint+ilo:eint+ihi) = eosData(eintB+ilo:eintB+ihi)
!       eosSingleData(gamc+ilo:gamc+ihi) = eosData(gamcB+ilo:gamcB+ihi)
!       eosSingleData(temp+ilo:temp+ihi) = eosData(tempB+ilo:temp+ihi)
! #ifdef FLASH_EOS_GAMMA
!       eos_gamma = eos_mfGamma(FLUIDB)
!       eos_gammam1 = 1./(eos_gamma - 1.)
!       eos_singleSpeciesA = eos_mfSpeciesA(FLUIDB)
!       eos_singleSpeciesZ = eos_mfSpeciesZ(FLUIDB)
! #endif
!       call Eos_call(mode, vecLen, eosSingleData, massFrac, mask, vecBegin,vecEnd, diagFlag)
!       !copy new fluid B quantities back into eosData
!       eosData(densB+ilo:densB+ihi)= eosSingleData(dens+ilo:dens+ihi)
!       eosData(eintB+ilo:eintB+ihi)= eosSingleData(eint+ilo:eint+ihi)
!       eosData(gamcB+ilo:gamcB+ihi)= eosSingleData(gamc+ilo:gamc+ihi)
!       eosData(tempB+ilo:tempA+ihi)= eosSingleData(temp+ilo:temp+ihi)

      !now we put it all back together
      do n = ilo, ihi
        !it's possible that after Eos/ after an update step that the component pressures are not equal
        !in this case we need to perform an iterative pressure relaxation to mechanical equilibrium
        !pressure relaxattion!!!!!!!

        !set a floor for the minimum volume fraction before a cell becomes pure
        !TODO:let's make this a runtime parameter at some point...
        fA = eosData(fracA+n)
        fB = eosData(fracB+n)
        ! if (fA < 1.e-8) then
        !   eosData(fracA+n) = 0.
        !   eosData(fracB+n) = 1.
        !   eosData(densB+n) = eosData(dens+n)
        !   eosData(eintB+n) = eosData(eint+n)
        ! elseif (fB < 1.e-8) then
        !   eosData(fracA+n) = 1.
        !   eosData(fracB+n) = 0.
        !   eosData(densA+n) = eosData(dens+n)
        !   eosData(eintA+n) = eosData(eint+n)
        ! endif
        fA = eosData(fracA+n)
        gA = eosData(gamcA+n)
        fB = eosData(fracB+n)
        gB = eosData(gamcB+n)
        eold = eosData(eintB+n)

        !check now if we are a mixed cell
        if (fB < smallFrac) then
          !pure A
          eosData(fracA+n) = 1.
          eosData(densA+n) = eosData(dens+n)
          eosData(eintA +n) = eosData(eint+n)
          !the way he handle eos above presA already is in eosData(pres+n)
          eosData(pres +n) = presA(n)
          eosData(gamc +n) = eosData(gamcA+n)
          eosData(temp +n) = eosData(tempA+n)
#if N_EOS_TEMP > 1
#endif

          eosData(fracB+n) = 0.
          eosData(densB+n) = 1.e-12
          eosData(eintB+n) = 1.e-12
        elseif (fA < smallFrac) then
          !pure B
          eosData(fracB+n) = 1.
          eosData(densB +n) = eosData(dens+n)
          Pavg = (gA-1.)*(eosData(dens+n)*eosData(eint+n))
          eosData(eintB +n) = eosData(eint+n)
          eosData(pres +n) = presB(n)
          eosData(gamc +n) = eosData(gamcB+n)
          eosData(temp +n) = eosData(tempB+n)
#if N_EOS_TEMP > 1
#endif


          eosData(fracA+n) = 0.
          eosData(densA+n) = 1.e-12
          eosData(eintA+n) = 1.e-12
        else
          pA = (gA-1.)*(eosData(densA+N)*eosData(eintA+n))
          pB = (gB-1.)*(eosData(densB+N)*eosData(eintB+n))
          !TODO: should make # of iterations a runtime parameter
          do iter = 1, 500
            fA = eosData(fracA+n)
            fB = eosData(fracB+n)
            eA = eosData(eintA+n)*eosData(densA+n)
            eB = eosData(eintB+n)*eosData(densB+n)
            pA = (gA-1.)*(eosData(densA+N)*eosData(eintA+n))
            pB = (gB-1.)*(eosData(densB+N)*eosData(eintB+n))

            pA = max(1.e-12, pA)
            pB = max(1.e-12, pB)
            Pavg = (fA/gA+fB/gB)/(fA/(gA*pA+1.e-36)+fB/(gB*pB+1.e-36))
            if (max(abs(pA-pAvg),abs(pB-Pavg)) < 1.e-13) exit
            !!readjus volume fraction
            delfA = fA/(1.e-36+pA*gA)*(pA-Pavg)
            delfB = fB/(1.e-36+pB*gB)*(pB-Pavg)

            eosData(pres+n) = Pavg
            eosData(fracA+n) = fA + delfA
            eosData(fracB+n) = fB + delfB
            if (eosData(fracA+n) < smallFrac) then
              eosData(fracA+n) = 0.
              eosData(fracB+n) = 1.
              delfA = -fA
              delfB = 1.-fB
              eosData(densB+n) = eosData(dens+n)!fB*eosData(densB+n)/(eosData(fracB+n)+1.e-36)
              eosData(eintB+n) = eosData(eint+n)!(fB*eB-Pavg*delfB)/(eosData(densB+n)*eosData(fracB+n)+1.e-36)
              eosData(pres+n)  = (gB-1.)*(eosData(densB+N)*eosData(eintB+n))
              eosData(densA+n) = 1.e-12!eosData(densB+n)
              eosData(eintA+n) = 1.e-12!eosData(eintB+n)
              exit
            elseif (eosData(fracB+n) < smallFrac) then
              eosData(fracB+n) = 0.
              eosData(fracA+n) = 1.
              delfA = 1.-fA
              delfB = 0.-fB
              eosData(densA+n) = eosData(dens+n)!fA*eosData(densA+n)/(eosData(fracA+n)+1.e-36)
              eosData(eintA+n) = eosData(eint+n)!(fA*eA-Pavg*delfA)/(eosData(densA+n)*eosData(fracA+n)+1.e-36)
              eosData(pres+n)  = (gA-1.)*(eosData(densA+N)*eosData(eintA+n))
              eosData(densB+n) = 1.e-12!.e-12!eosData(densA+n)
              eosData(eintB+n) = 1.e-12!.e-12!eosData(eintA+n)
              exit
            else
              !!adustt density
              eosData(densA+n) = fA*eosData(densA+n)/(eosData(fracA+n)+1.e-36)
              eosData(densB+n) = fB*eosData(densB+n)/(eosData(fracB+n)+1.e-36)
              !adjust internal energy
              eosData(eintA+n) = (fA*eA-Pavg*delfA)/(eosData(densA+n)*eosData(fracA+n)+1.e-36)
              eosData(eintB+n) = (fB*eB-Pavg*delfB)/(eosData(densB+n)*eosData(fracB+n)+1.e-36)
            endif
          end do
          !now call EOS in DENS_PRES to get temp & eint consistent w/ EOS
          eosCellData(EOS_MFA_DENS) = eosData(densA+n)
          eosCellData(EOS_MFA_EINT) = eosData(eintA+n)
          eosCellData(EOS_MFA_GAMC) = eosData(gamcA+n)
          eosCellData(EOS_MFA_TEMP) = eosData(tempA+n)
          eosCellData(EOS_MFB_DENS) = eosData(densB+n)
          eosCellData(EOS_MFB_EINT) = eosData(eintB+n)
          eosCellData(EOS_MFB_GAMC) = eosData(gamcB+n)
          eosCellData(EOS_MFB_TEMP) = eosData(tempB+n)
          eosCellData(EOS_PRES) = eosData(pres+n)
          call Eos_twoCall(cellMode, 1, eosCellData, dmyA, dmyB, massFrac, mask, 1,1, diagFlag)

           eosData(eintA+n)= eosCellData(EOS_MFA_EINT)
           eosData(gamcA+n)= eosCellData(EOS_MFA_GAMC)
           eosData(tempA+n)= eosCellData(EOS_MFA_TEMP)
           eosData(eintB+n)= eosCellData(EOS_MFB_EINT)
           eosData(gamcB+n)= eosCellData(EOS_MFB_GAMC)
           eosData(tempB+n)= eosCellData(EOS_MFB_TEMP)
          !get single fluid states
          rhoA = eosCellData(EOS_MFA_DENS)*eosData(fracA+n)
          rhoB = eosCellData(EOS_MFB_DENS)*eosData(fracB+n)
          eosData(dens+n) = rhoA + rhoB
          eosData(eint+n) = (eosCellData(EOS_MFA_EINT)*rhoA + eosCellData(EOS_MFB_EINT)*rhoB) &
                            /eosData(dens+n)
          eosData(gamc+n) = 1./(eosData(fracA+n)/eosCellData(EOS_MFA_GAMC)&
                               +eosData(fracB+n)/eosCellData(EOS_MFB_GAMC))
          nA = rhoA/eos_mfSpeciesA(FLUIDA)
          nB = rhoB/eos_mfSpeciesA(FLUIDB)
          eosData(temp+n) = (nA*eosCellData(EOS_MFA_TEMP) + nB*eosCellData(EOS_MFB_TEMP))/(nA+nB)
        endif
      enddo
    enddo
    !call Eos in DENS_PRES mode to get temps right


    return
end subroutine Eos_vof
