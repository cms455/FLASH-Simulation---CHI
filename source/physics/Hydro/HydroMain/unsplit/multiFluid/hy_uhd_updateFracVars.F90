!this subroutine is for updating the volume fraction in a cell as
!well as the component fluid variables
!followed by a pressure relaxation
subroutine hy_uhd_updateFracVars(U, FL, FR, GL, GR, HL, HR, VFL, VFR, VGL, VGR, VHL, VHR, dt, del)

#include "Flash.h"
#include "UHD.h"

    real, dimension(NFLUXES), intent(IN) :: FL,FR,GL,GR,HL,HR
    real, dimension(2,NFLUIDS), intent(IN) :: VFL,VFR,VGL,VGR,VHL,VHR
    real, dimension(NUNK_VARS), intent(INOUT) :: U
    real, dimension(MDIM), intent(IN) :: del
    real, intent(IN) :: dt

    real, dimension(MDIM) :: dtdx
    real, dimension(NFLUIDS) :: frac_old, frac_adv, frac_new, dens_old, dens_new, eint_old, eint_new, &
                                gamm_old, gamm_adv, ratioFR, ratioFL, ratioGR, ratioGL, &
                                ratioHR, ratioHL, ratioE, pres_new, delF, ratioVR, ratioVL
    real, dimension(2,NFLUIDS) :: dVolu_adv
    integer :: ifluid
    real :: sumV, divV, pres, gammc_old, du_tot, gammci, CellVol

    dtdx(DIR_X) = dt/del(DIR_X)
    cellvol = 1.
#if NDIM > 1
    dtdx(DIR_Y) = dt/del(DIR_Y)
    cellvol = del(DIR_X)*del(DIR_Y)
#if NDIM > 2
    dtdx(DIR_Z) = dt/del(DIR_Z)
    cellvol = cellvol*del(DIR_Z)
#endif
#endif
    !ratio of advected volumes
    sumV = sum(VFR(1,:))+1.e-12
    ratioFR = VFR(1,:)/(sumV)
    sumV = sum(VFL(1,:))+1.e-12
    ratioFL = VFL(1,:)/(sumV)
#if NDIM > 1
    ! CellVol = CellVol*del(DIR_Y)
    sumV = sum(VGR(1,:))
    ratioGR = VGR(1,:)/(sumV+1.e-13)
    sumV = sum(VGL(1,:))
    ratioGL = VGL(1,:)/(sumV+1.e-13)
    ! ratioGR = 0.
    ! ratioGL = 0.
#if NDIM > 2
    ! CellVol = CellVol*del(DIR_Z)
    sumV = sum(VHR(1,:))
    ratioHR = VHR(1,:)/(sumV+1.e-13)
    sumV = sum(VHL(1,:))
    ratioHL = VHL(1,:)/(sumV+1.e-13)
#endif
#endif

    !begin with the update to the volume fractions
    frac_old(1) = U(MFA_FRAC)
    gamm_old(1) = U(MFA_GAMC)
    dens_old(1) = U(MFA_FRAC)*U(MFA_DENS)
    eint_old(1) = dens_old(1)*U(MFA_EINT)
    frac_old(2) = U(MFB_FRAC)
    gamm_old(2) = U(MFB_GAMC)
    dens_old(2) = U(MFB_FRAC)*U(MFB_DENS)
    eint_old(2) = dens_old(2)*U(MFB_EINT)

    gammc_old = 0.
    do ifluid = 1, NFLUIDS
      gammc_old = gammc_old + frac_old(ifluid)/gamm_old(ifluid)
    enddo
    gammc_old = 1./gammc_old
    !calculate advective changes to volume fractions
    do ifluid = 1, NFLUIDS
      dVolu_adv(:,ifluid) =   ((VFR(:,ifluid) - VFL(:,ifluid)) &
#if NDIM > 1
                          +(    VGR(:,ifluid) - VGL(:,ifluid)) &
#if NDIM > 2
                          -    VHR(:,ifluid) - VHL(:,ifluid) &
#endif
#endif
                            )
    dvolu_adv(:,ifluid) = dVolu_adv(:,ifluid)/CellVol
    frac_adv(ifluid) = frac_old(ifluid) - dVolu_adv(1,ifluid)
    frac_adv(ifluid) = max(frac_adv(ifluid),1.e-36)

    !use advected fractions to calculate an advected gamma
    !this is just the volume weighted effective polytropic index for the new (advected) volume
    gamm_adv(ifluid) = frac_adv(ifluid)/(frac_old(ifluid)/gamm_old(ifluid) - dVolu_adv(2,ifluid)+1.e-36)
  enddo
  ! U(XTRA_VAR) = dvolu_adv(1,2)


    !divide density flux into fluid components based on advected volumes
    do ifluid = 1, NFLUIDS
      dens_new(ifluid) = dens_old(ifluid) - (                    &
           dtdx(DIR_X)*(ratioFR(ifluid)*FR(HY_DENS_FLUX) - ratioFL(ifluid)*FL(HY_DENS_FLUX)) &
#if NDIM > 1
         + dtdx(DIR_Y)*(ratioGR(ifluid)*GR(HY_DENS_FLUX) - ratioGL(ifluid)*GL(HY_DENS_FLUX)) &
#if NDIM > 2
         + dtdx(DIR_Z)*(ratioHR(ifluid)*GR(HY_DENS_FLUX) - ratioGL(ifluid)*GL(HY_DENS_FLUX)) &
#endif
#endif
          )
    enddo

    !need to handle update to internal energy
    !first divide advective internal energy flux by advected volumes
    do ifluid = 1, NFLUIDS
      eint_new(ifluid) = eint_old(ifluid) - (                    &
           dtdx(DIR_X)*(ratioFR(ifluid)*FR(HY_EINT_FLUX) - ratioFL(ifluid)*FL(HY_EINT_FLUX)) &
#if NDIM > 1
         + dtdx(DIR_Y)*(ratioGR(ifluid)*GR(HY_EINT_FLUX) - ratioGL(ifluid)*GL(HY_EINT_FLUX)) &
#if NDIM > 2
         + dtdx(DIR_Z)*(ratioHR(ifluid)*GR(HY_EINT_FLUX) - ratioGL(ifluid)*GL(HY_EINT_FLUX)) &
#endif
#endif
          )
    enddo
    !calculate PdV work
    divV = 1. - sum(frac_adv(:))
    !TODO: this should either be replaced w/ an Eos call on the advected energies
    !      or saved from the previous time-step
    Pres = U(PRES_VAR)!dens_old(1)*eint_old(1)*(U(MFA_GAME)-1.)
    gammci = 0.
    do ifluid = 1, NFLUIDS
      gamm_adv(ifluid) = max(gamm_adv(ifluid),1.e-15)
      gammci = gammci + frac_adv(ifluid)/(1.e-36+gamm_adv(ifluid))
    enddo

    ! divV = 0.
    do ifluid = 1, NFLUIDS
      frac_new(ifluid) = frac_adv(ifluid) + divV*frac_adv(ifluid)/( gammci*gamm_adv(ifluid)+1.e-36 )
      eint_new(ifluid) = eint_new(ifluid) - divV*Pres*frac_adv(ifluid)/( gammci*gamm_adv(ifluid)+1.e-36 )
      eint_new(ifluid) = max(1.e-12,eint_new(ifluid))
    enddo
    !enforce energy conservation by distributing remaining energy
    !according to the ratio of internal energies
    du_tot = U(DENS_VAR)*U(EINT_VAR) - sum(eint_new(:))
    ratioE = eint_new/sum(eint_new(:))
    do ifluid = 1, NFLUIDS
      eint_new(ifluid) = eint_new(ifluid) + ratioE(ifluid)*du_tot
    enddo





    ! dens_new = dens_new+1.e-36
    if (frac_new(1) < 1.e-8) then
      U(MFA_FRAC) = 0.
      U(MFA_DENS) = 1.e-12!U(DENS_VAR)
      U(MFA_EINT) = 1.e-12!U(EINT_VAR)

      U(MFB_FRAC) = 1.!frac_new(2)
      U(MFB_DENS) = U(DENS_VAR)
      U(MFB_EINT) = U(EINT_VAR)
    elseif (frac_new(2) < 1.e-8) then
      U(MFA_FRAC) = 1.!frac_new(1)
      U(MFA_DENS) = U(DENS_VAR)
      U(MFA_EINT) = U(EINT_VAR)

      U(MFB_FRAC) = 0.
      U(MFB_DENS) = 1.e-12!U(DENS_VAR)
      U(MFB_EINT) = 1.e-12!U(EINT_VAR)
    else
      U(MFA_FRAC) = frac_new(1)
      U(MFA_DENS) = max(dens_new(1)/(abs(frac_new(1))+1.e-12), 1.e-12)
      U(MFA_EINT) = max(1.e-12,eint_new(1)/(dens_new(1)+1.e-12))

      U(MFB_FRAC) = frac_new(2)
      U(MFB_DENS) = max(dens_new(2)/(abs(frac_new(2))+1.e-12),1.e-12)
      U(MFB_EINT) = max(1.e-12,eint_new(2)/(dens_new(2)+1.e-12))
    endif

    U(DENS_VAR) = sum(dens_new)!U(MFA_FRAC)*U(MFA_DENS) + U(MFB_FRAC)*U(MFB_DENS)
    U(EINT_VAR) = sum(eint_new)/U(DENS_VAR)

endsubroutine hy_uhd_updateFracVars

