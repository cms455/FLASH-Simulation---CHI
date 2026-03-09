!!****if* source/physics/Eos/EosMain/Eos_getData
!! NAME
!!
!!  Eos_getData
!! 
!! SYNOPSIS
!!
!!  call Eos_getData(  integer(IN) :: axis,
!!                     integer(IN) :: pos(MDIM),
!!                     integer(IN) :: vecLen,
!!                  real, pointer  :: solnData(:,:,:,:),
!!                     integer(IN) :: gridDataStruct,
!!                     real(OUT)   :: eosData(:),
!!            optional,real(OUT)   :: massFrac(:),
!!         optional,logical(INOUT) :: eosMask(EOS_VARS+1:) )
!!
!! DESCRIPTION
!!
!! Eos_getData gets data from a Grid data structure into an eosData array, for
!! passing to a subsequent Eos call. Additionally, mass fractions from the Grid
!! data structure may be extracted to the optional massFrac argument array.
!!
!! The Eos_wrapped function is provided for the user's convenience and acts as a simple
!! wrapper to the Eos interface. The Eos interface uses a single, flexible data
!! structure "eosData" to pass the thermodynamic quantities in and out of the
!! function (see Eos). The wrapper hides formation and use of eosData
!! from the users. The wrapper function uses the Eos_getData function to construct the 
!! data structure eosData.
!!
!! While Eos does not know anything about blocks, Eos_getData takes its
!! input thermodynamic state variables from a given block's storage area,
!! a vector at a time. It works by taking a selected vector of a block
!! described by the arguments axis, pos and vecLen.
!!
!!
!!  ARGUMENTS 
!!
!!   
!!   axis : the dimension of the vector in the block's storage
!!   pos  : the starting indices of the vector in the block. Note that the
!!          vector has to provide the starting indices for all dimensions
!!   vecLen : the length of the vector
!!   solnData: data from the current block; unmodified on return.
!!              various components (variables) of solnData will determine the
!!              contents of eosData.
!!   gridDataStruct : the relevant grid data structure, on whose data Eos was applied.
!!                    One of CENTER, FACEVAR{X,Y,Z}, GRIDVAR, defined in constants.h .
!!   eosData : the data structure native to the Eos unit; input and to Eos() as
!!             well as output from Eos().
!!   massFrac : this is an optional argument which is used when there is more 
!!              than one species in the simulation
!!   eosMask : if the caller passes in an eosMask array, Eos_getData may modify
!!             this mask for the following Eos() calls, probably removing
!!             some of the requested derived quantities.
!!             Not used in the current implementation.
!!
!!  EXAMPLE 
!!      if axis = IAXIS, pos(IAXIS)=1,pos(JAXIS)=1,pos(KAXIS)=1 and vecLen=4
!!      then Eos is to be applied to four cells in the first row along IAXIS
!!      of the lower left hand corner of the guard cells in the block. 
!!
!!      However if the value were
!!         pos(IAXIS)=iguard+1,
!!         pos(JAXIS)=jguard+1,
!!         pos(KAXIS)=kguard+1, vecLen = NYB, and axis = JAXIS
!!      then Eos is applied to the first column along Y axis in the interior of the block.
!!
!!  NOTES
!!
!!      This interface is called from Eos_wrappped, and is normally not called
!!      by user code directly.
!!
!!      The actual arguments in a call should match those used in a subsequent
!!      Eos_putData call that will extract results from the Eos() call out of
!!      the eosData array.
!!
!!      This interface is defined in Fortran Module 
!!      Eos_interface. All functions calling this routine should include
!!      a statement like
!!      use Eos_interface, ONLY : Eos_putData
!!
!!      This routine cannot use "INTERIOR" mode of indexing the range.  In the
!!      second example given above, although only the interior cells are being
!!      calculated with EOS, the range indices still must include the guard cells.
!!      See, for example, IsentropicVortex/Simulation_initBlock where the data is
!!      generated on INTERIOR cells with Grid_putRowData, but the same indices can't
!!      be used for the EOS call.
!!
!!  SEE ALSO
!!
!!     Eos
!!     Eos_putData
!!     Eos.h
!!
!!
!!***

! solnData depends on the ordering on unk
!!REORDER(4): solnData


subroutine Eos_getData(axis,pos,vecLen,solnData,gridDataStruct,eosData,massFrac, eosMask)

  use Eos_data, ONLY: eos_eintSwitch, eos_smalle, eos_mapLookup
  use Driver_interface, ONLY : Driver_abortFlash
  implicit none
  
#include "Eos.h"
#include "Eos_map.h"
#include "constants.h"
#include "Flash.h"
  
  integer, intent(in) :: axis, vecLen, gridDataStruct
  integer, dimension(MDIM), intent(in) :: pos
  real, dimension(:),intent(OUT) :: eosData
  real,dimension(:),optional,intent(OUT) :: massFrac
  logical, optional, INTENT(INOUT),dimension(EOS_VARS+1:) :: eosMask     
  real, pointer:: solnData(:,:,:,:)


  integer :: i,j,k,n,m,pres,dens,gamc,temp,abar,zbar,eint,ekin,entr
  integer :: densA, eintA, fracA, gamcA, gameA, tempA
  integer :: densB, eintB, fracB, gamcB, gameB, tempB
  integer :: mfaDens_map, mfaEint_map, mfaFrac_map, mfaGamc_map, mfaGame_map, mfaTemp_map
  integer :: mfbDens_map, mfbEint_map, mfbFrac_map, mfbGamc_map, mfbGame_map, mfbTemp_map
  integer :: pres_map,dens_map,gamc_map,game_map,temp_map,entr_map
  integer :: eint_map,ener_map, velx_map, vely_map, velz_map, sumy_map, ye_map
  integer :: momx_map, momy_map, momz_map, cnrg_map
  integer :: ib,ie,jb,je,kb,ke
  real :: kineticEnergy, internalEnergy, specificEnergy
#if N_EOS_TEMP > 1
  integer :: tempIon,tempEle,tempRad
  integer :: eintIon,eintEle,eintRad
  integer :: presIon,presEle,presRad
  integer :: temp1_map,temp2_map,temp3_map
  integer :: eint1_map,eint2_map,eint3_map
  integer :: pres1_map,pres2_map,pres3_map
  integer :: entrEle, sele_map
  integer :: entrRad, srad_map

  integer :: eionA, eeleA, eradA
  integer :: tionA, teleA, tradA
  integer :: pionA, peleA, pradA
  integer :: eionB, eeleB, eradB
  integer :: tionB, teleB, tradB
  integer :: pionB, peleB, pradB

  integer :: mfaEion_map, mfaEele_map, mfaErad_map
  integer :: mfaTion_map, mfaTele_map, mfaTrad_map
  integer :: mfaPion_map, mfaPele_map, mfaPrad_map
  integer :: mfbEion_map, mfbEele_map, mfbErad_map
  integer :: mfbTion_map, mfbTele_map, mfbTrad_map
  integer :: mfbPion_map, mfbPele_map, mfbPrad_map
#endif
!! ---------------------------------------------------------------------------------
  ! Test calling arguments

  ! Initializations:   grab the solution data from UNK and determine
  !   the length of the data being operated upon
  
  ib=pos(IAXIS)
  jb=pos(JAXIS)
  kb=pos(KAXIS)
  ie=pos(IAXIS)
  je=pos(JAXIS)
  ke=pos(KAXIS)
  select case(axis)
  case(IAXIS)
     ie=ie+vecLen-1
  case(JAXIS)
     je=je+vecLen-1
  case(KAXIS)
     ke=ke+vecLen-1
  end select
  ! These integers are indexes into the location in eosData just before the storage area for the appropriate variable.
  pres = (EOS_PRES-1)*vecLen
  dens = (EOS_DENS-1)*vecLen
  temp = (EOS_TEMP-1)*vecLen
  gamc = (EOS_GAMC-1)*vecLen
  eint = (EOS_EINT-1)*vecLen
  ekin = (EOS_EKIN-1)*vecLen
  abar = (EOS_ABAR-1)*vecLen
  zbar = (EOS_ZBAR-1)*vecLen
  entr = (EOS_ENTR-1)*vecLen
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
#ifdef EOS_ENTRELE
  entrEle = (EOS_ENTRELE-1)*vecLen
#endif
#ifdef EOS_ENTRRAD
  entrRad = (EOS_ENTRRAD-1)*vecLen
#endif
  

  densA = (EOS_MFA_DENS-1)*vecLen
  eintA = (EOS_MFA_EINT-1)*vecLen
  fracA = (EOS_MFA_FRAC-1)*vecLen
  gamcA = (EOS_MFA_GAMC-1)*vecLen
  gameA = (EOS_MFA_GAME-1)*vecLen
  tempA = (EOS_MFA_TEMP-1)*vecLen

  densB = (EOS_MFB_DENS-1)*vecLen
  eintB = (EOS_MFB_EINT-1)*vecLen
  fracB = (EOS_MFB_FRAC-1)*vecLen
  gamcB = (EOS_MFB_GAMC-1)*vecLen
  gameB = (EOS_MFB_GAME-1)*vecLen
  tempB = (EOS_MFB_TEMP-1)*vecLen

#if N_EOS_TEMP > 1
  tionA = (EOS_MFA_TEMPION-1)*vecLen
  eionA = (EOS_MFA_EION-1)*vecLen
  pionA = (EOS_MFA_PION-1)*vecLen
  teleA = (EOS_MFA_TEMPELE-1)*vecLen
  eeleA = (EOS_MFA_EELE-1)*vecLen
  peleA = (EOS_MFA_PELE-1)*vecLen
  tradA = (EOS_MFA_TEMPRAD-1)*vecLen
  eradA = (EOS_MFA_ERAD-1)*vecLen
  pradA = (EOS_MFA_PRAD-1)*vecLen

  tionB = (EOS_MFB_TEMPION-1)*vecLen
  eionB = (EOS_MFB_EION-1)*vecLen
  pionB = (EOS_MFB_PION-1)*vecLen
  teleB = (EOS_MFB_TEMPELE-1)*vecLen
  eeleB = (EOS_MFB_EELE-1)*vecLen
  peleB = (EOS_MFB_PELE-1)*vecLen
  tradB = (EOS_MFB_TEMPRAD-1)*vecLen
  eradB = (EOS_MFB_ERAD-1)*vecLen
  pradB = (EOS_MFB_PRAD-1)*vecLen
#endif

  pres_map = eos_mapLookup(EOSMAP_PRES,EOS_IN,gridDataStruct)
  dens_map = eos_mapLookup(EOSMAP_DENS,EOS_IN,gridDataStruct)
  temp_map = eos_mapLookup(EOSMAP_TEMP,EOS_IN,gridDataStruct)
  gamc_map = eos_mapLookup(EOSMAP_GAMC,EOS_IN,gridDataStruct)
  game_map = eos_mapLookup(EOSMAP_GAME,EOS_IN,gridDataStruct)
  eint_map = eos_mapLookup(EOSMAP_EINT,EOS_IN,gridDataStruct)
  ener_map = eos_mapLookup(EOSMAP_ENER,EOS_IN,gridDataStruct)
  velx_map = eos_mapLookup(EOSMAP_VELX,EOS_IN,gridDataStruct)
  vely_map = eos_mapLookup(EOSMAP_VELY,EOS_IN,gridDataStruct)
  velz_map = eos_mapLookup(EOSMAP_VELZ,EOS_IN,gridDataStruct)
  sumy_map = eos_mapLookup(EOSMAP_SUMY,EOS_IN,gridDataStruct)
  ye_map   = eos_mapLookup(EOSMAP_YE,  EOS_IN,gridDataStruct)
  entr_map = eos_mapLookup(EOSMAP_ENTR,EOS_IN,gridDataStruct)
  cnrg_map = eos_mapLookup(EOSMAP_CNRG,EOS_IN,gridDataStruct)
  momx_map = eos_mapLookup(EOSMAP_MOMX,EOS_IN,gridDataStruct)
  momy_map = eos_mapLookup(EOSMAP_MOMY,EOS_IN,gridDataStruct)
  momz_map = eos_mapLookup(EOSMAP_MOMZ,EOS_IN,gridDataStruct)
#if N_EOS_TEMP > 1
  temp1_map = eos_mapLookup(EOSMAP_TEMP1,EOS_IN,gridDataStruct)
  temp2_map = eos_mapLookup(EOSMAP_TEMP2,EOS_IN,gridDataStruct)
  temp3_map = eos_mapLookup(EOSMAP_TEMP3,EOS_IN,gridDataStruct)
  eint1_map = eos_mapLookup(EOSMAP_EINT1,EOS_IN,gridDataStruct)
  eint2_map = eos_mapLookup(EOSMAP_EINT2,EOS_IN,gridDataStruct)
  eint3_map = eos_mapLookup(EOSMAP_EINT3,EOS_IN,gridDataStruct)
  pres1_map = eos_mapLookup(EOSMAP_PRES1,EOS_IN,gridDataStruct)
  pres2_map = eos_mapLookup(EOSMAP_PRES2,EOS_IN,gridDataStruct)
  pres3_map = eos_mapLookup(EOSMAP_PRES3,EOS_IN,gridDataStruct)
#endif


  mfaDens_map = eos_mapLookup(EOSMAP_MF_DENS,EOS_IN,gridDataStruct)+MFA_BEGIN-1
  mfaEint_map = eos_mapLookup(EOSMAP_MF_EINT,EOS_IN,gridDataStruct)+MFA_BEGIN-1
  mfaFrac_map = eos_mapLookup(EOSMAP_MF_FRAC,EOS_IN,gridDataStruct)+MFA_BEGIN-1
  mfaGamc_map = eos_mapLookup(EOSMAP_MF_GAMC,EOS_IN,gridDataStruct)+MFA_BEGIN-1
  mfaGame_map = eos_mapLookup(EOSMAP_MF_GAME,EOS_IN,gridDataStruct)+MFA_BEGIN-1
  mfaTemp_map = eos_mapLookup(EOSMAP_MF_TEMP,EOS_IN,gridDataStruct)+MFA_BEGIN-1

  mfbDens_map = eos_mapLookup(EOSMAP_MF_DENS,EOS_IN,gridDataStruct)+MFB_BEGIN-1
  mfbEint_map = eos_mapLookup(EOSMAP_MF_EINT,EOS_IN,gridDataStruct)+MFB_BEGIN-1
  mfbFrac_map = eos_mapLookup(EOSMAP_MF_FRAC,EOS_IN,gridDataStruct)+MFB_BEGIN-1
  mfbGamc_map = eos_mapLookup(EOSMAP_MF_GAMC,EOS_IN,gridDataStruct)+MFB_BEGIN-1
  mfbGame_map = eos_mapLookup(EOSMAP_MF_GAME,EOS_IN,gridDataStruct)+MFB_BEGIN-1
  mfbTemp_map = eos_mapLookup(EOSMAP_MF_TEMP,EOS_IN,gridDataStruct)+MFB_BEGIN-1

#if N_EOS_TEMP > 1
  mfaTion_map = eos_mapLookup(EOSMAP_MF_TEMPION,EOS_IN,gridDataStruct)+MFA_BEGIN-1
  mfaTele_map = eos_mapLookup(EOSMAP_MF_TEMPELE,EOS_IN,gridDataStruct)+MFA_BEGIN-1
  mfaTrad_map = eos_mapLookup(EOSMAP_MF_TEMPRAD,EOS_IN,gridDataStruct)+MFA_BEGIN-1
  mfaPion_map = eos_mapLookup(EOSMAP_MF_PRESION,EOS_IN,gridDataStruct)+MFA_BEGIN-1
  mfaPele_map = eos_mapLookup(EOSMAP_MF_PRESELE,EOS_IN,gridDataStruct)+MFA_BEGIN-1
  mfaPrad_map = eos_mapLookup(EOSMAP_MF_PRESRAD,EOS_IN,gridDataStruct)+MFA_BEGIN-1
  mfaEion_map = eos_mapLookup(EOSMAP_MF_EINTION,EOS_IN,gridDataStruct)+MFA_BEGIN-1
  mfaEele_map = eos_mapLookup(EOSMAP_MF_EINTELE,EOS_IN,gridDataStruct)+MFA_BEGIN-1
  mfaErad_map = eos_mapLookup(EOSMAP_MF_EINTRAD,EOS_IN,gridDataStruct)+MFA_BEGIN-1

  mfbTion_map = eos_mapLookup(EOSMAP_MF_TEMPION,EOS_IN,gridDataStruct)+MFB_BEGIN-1
  mfbTele_map = eos_mapLookup(EOSMAP_MF_TEMPELE,EOS_IN,gridDataStruct)+MFB_BEGIN-1
  mfbTrad_map = eos_mapLookup(EOSMAP_MF_TEMPRAD,EOS_IN,gridDataStruct)+MFB_BEGIN-1
  mfbPion_map = eos_mapLookup(EOSMAP_MF_PRESION,EOS_IN,gridDataStruct)+MFB_BEGIN-1
  mfbPele_map = eos_mapLookup(EOSMAP_MF_PRESELE,EOS_IN,gridDataStruct)+MFB_BEGIN-1
  mfbPrad_map = eos_mapLookup(EOSMAP_MF_PRESRAD,EOS_IN,gridDataStruct)+MFB_BEGIN-1
  mfbEion_map = eos_mapLookup(EOSMAP_MF_EINTION,EOS_IN,gridDataStruct)+MFB_BEGIN-1
  mfbEele_map = eos_mapLookup(EOSMAP_MF_EINTELE,EOS_IN,gridDataStruct)+MFB_BEGIN-1
  mfbErad_map = eos_mapLookup(EOSMAP_MF_EINTRAD,EOS_IN,gridDataStruct)+MFB_BEGIN-1
#endif

  if(gridDataStruct == SCRATCH) then
     call Driver_abortFlash("Eos_getData : the use of SCRATCH is deprecated")
  end if

  if(present(massFrac)) then
     m=1
     do k = kb,ke
        do j = jb,je
           do i = ib,ie
              do n = SPECIES_BEGIN,SPECIES_END
                 massFrac(m) = solnData(n,i,j,k)
                 m=m+1
              end do
           end do
        end do
     end do
  end if

  n = 0
  do k = kb,ke
     do j = jb,je
        do i = ib,ie
           n=n+1
#ifdef FLASH_HIGH_ORDER
           if (momx_map > 0 .AND. momy_map > 0 .AND. momz_map > 0) then
             kineticEnergy = 0.5*cons_ekin(solnData(momx_map,i,j,k)**2 , &
                                           solnData(momy_map,i,j,k)**2 , &
                                           solnData(momz_map,i,j,k)**2)
              ! kineticEnergy  = 0.5*(solnData(momx_map,i,j,k)**2 + &
              !                       solnData(momy_map,i,j,k)**2 + &
              !                       solnData(momz_map,i,j,k)**2)
           else
              kineticEnergy = 0.0
           end if
           kineticEnergy = kineticEnergy/solnData(dens_map,i,j,k)**2
           eosData(ekin+n) = kineticEnergy

           if (eint_map /= NONEXISTENT) then
              internalEnergy  = solnData(eint_map,i,j,k)
              if(cnrg_map /= NONEXISTENT) then
                specificEnergy = solnData(cnrg_map,i,j,k)/solnData(dens_map,i,j,k)
                 if ( specificEnergy - kineticEnergy > max(eos_smalle, eos_eintSwitch*kineticEnergy)) then
                    internalEnergy = specificEnergy - kineticEnergy
                 end if
              end if
           else if(game_map /= NONEXISTENT .and. pres_map /= NONEXISTENT) then ! This case should be usable for R(elativistic)HD - KW
              internalEnergy  = solnData(pres_map,i,j,k) / solnData(dens_map,i,j,k) / &
                                   (solnData(game_map,i,j,k) - 1.0)
              if(cnrg_map /= NONEXISTENT) then
                specificEnergy = solnData(cnrg_map,i,j,k)/solnData(dens_map,i,j,k)
                 if ( specificEnergy - kineticEnergy > max(eos_smalle, eos_eintSwitch*kineticEnergy)) then
                    internalEnergy = specificEnergy - kineticEnergy
                 end if
              end if
           else if(ener_map /= NONEXISTENT) then
              internalEnergy = specificEnergy-kineticEnergy
           else
              internalEnergy = eos_smalle
           endif
           

#else
           if (velx_map > 0 .AND. vely_map > 0 .AND. velz_map > 0) then
              kineticEnergy  = 0.5*(solnData(velx_map,i,j,k)**2 + &
                                    solnData(vely_map,i,j,k)**2 + &
                                    solnData(velz_map,i,j,k)**2)
           else
              kineticEnergy = 0.0
           end if
           
           eosData(ekin+n) = kineticEnergy
           !! kineticEnergy holds velocity vector information -- 1/2 * Vmag**2
           !! internalEnergy holds eint (directly)  or energyTotal - ekinetic (calculated),
           !!          depending upon eintSwitch
           if(eint_map /= NONEXISTENT) then
              internalEnergy  = solnData(eint_map,i,j,k)
              if(ener_map /= NONEXISTENT) then
                 if ( solnData(ener_map,i,j,k) - kineticEnergy > max(eos_smalle, eos_eintSwitch*kineticEnergy)) then
                    internalEnergy = solnData(ener_map,i,j,k) - kineticEnergy
                 end if
              end if
           else if(game_map /= NONEXISTENT) then ! This case should be usable for R(elativistic)HD - KW
              internalEnergy  = solnData(pres_map,i,j,k) / solnData(dens_map,i,j,k) / &
                                   (solnData(game_map,i,j,k) - 1.0)
              if(ener_map /= NONEXISTENT) then
                 if ( solnData(ener_map,i,j,k) - kineticEnergy > max(eos_smalle, eos_eintSwitch*kineticEnergy)) then
                    internalEnergy = solnData(ener_map,i,j,k) - kineticEnergy
                 end if
              end if
           else if(ener_map /= NONEXISTENT) then
              internalEnergy = solnData(ener_map,i,j,k)-kineticEnergy
           else
              internalEnergy = eos_smalle
           endif
           
#endif
           if (mfaDens_map /= NONEXISTENT) then
             eosData(densA+n) = solnData(mfaDens_map,i,j,k)
             eosData(eintA+n) = solnData(mfaEint_map,i,j,k)
             eosData(fracA+n) = solnData(mfaFrac_map,i,j,k)
             eosData(gamcA+n) = solnData(mfaGamc_map,i,j,k)
             eosData(gameA+n) = solnData(mfaGame_map,i,j,k)
             eosData(tempA+n) = solnData(mfaTemp_map,i,j,k)

             eosData(densB+n) = solnData(mfbDens_map,i,j,k)
             eosData(eintB+n) = solnData(mfbEint_map,i,j,k)
             eosData(fracB+n) = solnData(mfbFrac_map,i,j,k)
             eosData(gamcB+n) = solnData(mfbGamc_map,i,j,k)
             eosData(gameB+n) = solnData(mfbGame_map,i,j,k)
             eosData(tempB+n) = solnData(mfbTemp_map,i,j,k)
             ! print *, n, solnData(MFA_EINT,i,j,k), eosData(mfai+n)
             internalEnergy = eosData(fracA+n)*eosData(densA+n)*eosData(eintA+n) + &
                              eosData(fracB+n)*eosData(densB+n)*eosData(eintB+n)
             internalEnergy = internalEnergy/solnData(dens_map,i,j,k)
#if N_EOS_TEMP > 1
             eosData(tionA+n) = solnData(mfaTion_map,i,j,k)
             eosData(teleA+n) = solnData(mfaTele_map,i,j,k)
             eosData(tradA+n) = solnData(mfaTrad_map,i,j,k)

             eosData(pionA+n) = solnData(mfaPion_map,i,j,k)
             eosData(peleA+n) = solnData(mfaPele_map,i,j,k)
             eosData(pradA+n) = solnData(mfaPrad_map,i,j,k)

             eosData(eionA+n) = solnData(mfaEion_map,i,j,k)
             eosData(eeleA+n) = solnData(mfaEele_map,i,j,k)
             eosData(eradA+n) = solnData(mfaErad_map,i,j,k)

             eosData(tionB+n) = solnData(mfbTion_map,i,j,k)
             eosData(teleB+n) = solnData(mfbTele_map,i,j,k)
             eosData(tradB+n) = solnData(mfbTrad_map,i,j,k)

             eosData(pionB+n) = solnData(mfbPion_map,i,j,k)
             eosData(peleB+n) = solnData(mfbPele_map,i,j,k)
             eosData(pradB+n) = solnData(mfbPrad_map,i,j,k)

             eosData(eionB+n) = solnData(mfbEion_map,i,j,k)
             eosData(eeleB+n) = solnData(mfbEele_map,i,j,k)
             eosData(eradB+n) = solnData(mfbErad_map,i,j,k)
#endif
           endif
           internalEnergy = max(internalEnergy, eos_smalle)
           eosData(eint+n) = internalEnergy
           
           eosData(pres+n) = solnData(pres_map,i,j,k)
           eosData(dens+n) = solnData(dens_map,i,j,k)
           eosData(temp+n) = solnData(temp_map,i,j,k)
           eosData(gamc+n) = solnData(gamc_map,i,j,k)

           if((ye_map /= NONEXISTENT).and.(sumy_map /= NONEXISTENT)) then
              !! cal says abar=1/sumy
              !! cal says zbar=ye / sumy and he claims sumy are never zero
              eosData(abar+n) =  1.0 /  solnData(sumy_map,i,j,k)
              eosData(zbar+n) = solnData(ye_map,i,j,k) /  solnData(sumy_map,i,j,k)
           endif
           if(entr_map /= NONEXISTENT) eosData(entr+n) = solnData(entr_map,i,j,k)
#if N_EOS_TEMP > 1
#endif
        end do
     end do
  end do
  
  return
  contains
    function cons_ekin(x2, y2, z2) result(ekin)
        real, intent(IN) :: x2, y2, z2
        real ::  s1, s2, s3, ekin
        s1 = (x2 + y2) + z2
        s2 = (y2 + z2) + x2
        s3 = (x2 + z2) + y2

        ekin = 0.5*(max(s1,s2,s3)+min(s1,s2,s3))
    end function cons_ekin

end subroutine Eos_getData 



