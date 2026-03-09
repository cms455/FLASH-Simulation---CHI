
!!****f* physics/materialProperties/Conductivity/ConductivityMain/unitTest
!!
!! NAME
!!
!!  Cond_unitTest
!!
!! SYNOPSIS
!!
!!  Cond_unitTest(integer, intent(in)::fileUnit,
!!                        logical, intent(inout)::perfect  )
!!
!! DESCRIPTION
!!
!!  This is a unitTest setup for testing the Conductivity
!!      unit.  Normally called from Driver_evolveFlash within a Simulation unitTest
!!  See, for example, source/physics/materialProperties/Conductivity/ConductivityMain/unitTest
!!
!! ARGUMENTS
!!
!!    fileUnit  -- number of file unit for diagnostic output
!!    perfect   -- if .true., unitTest has returned correctly
!!
!! NOTES
!!  In the Simulation unit, you must set your Config file to
!!    REQUIRES physics/materialProperties/Conductivity/ConductivityMain/unitTest

!!
!!***

subroutine Cond_unitTest(fileUnit,perfect)
!------------------------------------------------------------------------
    use Conductivity_interface, ONLY : Conductivity
    use Conductivity_data, ONLY: cond_navo
    use eos_tabData,      ONLY :  eos_useLogTables,          &
                                EOS_TAB_NCOMP,         &
                                EOS_TAB_NALLTAB,         &
                                EOS_TAB_FOR_ION,         &
                                EOS_TAB_FOR_ELE,         &
                                EOS_TAB_FOR_MAT,         &
                                EOS_TABVT_ZF,         &
                                EOS_TABVT_EN,         &
                                EOS_TABVT_PR,         &
                                EOS_TABVT_HC,         &
                                EOS_TABVT_ENTR,       &
                                eosT_tableGroupDescT, &
                                eosT_varAllTablesPT, &
                                eosT_oneVarTablePT

    !AR: interface to call different readers
    use eos_tabInterface, ONLY : eos_tabReadIonmixTables,  &
                                eos_tabReadIonmix4Tables,  &
                                eos_tabReadPropaceosTables,&
                                eos_tabReadOpacplotTables
    implicit none
#include "constants.h"
#include "Flash.h"


    integer, intent(in)         :: fileUnit
    logical, intent(inout)      :: perfect

    real, dimension(NUNK_VARS) :: solnVec
    real :: zbar, abar, sumy, ye
    real :: nion, tion
    real :: nele, tele
    integer :: ndens, ntemp, d, t
    real :: diffCoeff, isochoricCond

    logical            :: wanted(EOS_TAB_NCOMP,EOS_TAB_NALLTAB)
    type(eosT_varAllTablesPT), allocatable,target :: allTab(:)
    character (len=80) :: tableKind
    character (len=80) :: tableName
    character (len=80) :: groupName !AR: only opacplot uses this so I think we can omit it...
    integer :: i, specno

    real, allocatable, dimension(:) :: density, temperature
    real, allocatable, dimension(:,:) :: ionization

    integer,parameter :: fileCond=4


    open(fileCond,file="Conductivities.dat")
    !AR: this is all initialization of the data structurs expected by the table readers
    !    normally these are handled for each species by "eos_initTabulated", which also calls
    !    the appropriate reader (IONMIX, Propaceos, etc)
    !    I'm doing this here so that the tabulated data is local to this routine
    specno = 1
    allocate(allTab(1))
    do i = 1,EOS_TAB_NALLTAB
      !nullify pointers for tables of all types
      nullify(allTab(1)%tg(i)%table)
      nullify(allTab(1)%tg(i)%mgTable)
      allTab(1)%tg(i)%numTables = 0
      allTab(1)%tg(i)%td%ntemp = 0
      allTab(1)%tg(i)%td%ndens = 0
      allTab(1)%tg(i)%td%nmg = 0
      nullify(allTab(1)%tg(i)%td%Temperatures)
      nullify(allTab(1)%tg(i)%td%Densities)
      allTab(1)%tg(i)%td%isLog = .FALSE.
    end do

    allocate(allTab(specno)%tg(EOS_TABVT_ZF)%table(EOS_TAB_NCOMP))
    allocate(allTab(specno)%tg(EOS_TABVT_PR)%table(EOS_TAB_NCOMP))
    allocate(allTab(specno)%tg(EOS_TABVT_EN)%table(EOS_TAB_NCOMP))
    !end of initialization

    !AR: info we pass to table reader
    !       what table to open and which tables we want
    tableName = "al-imx-003.cn4"
    abar = 26.9815386
    wanted = .false.
    ! want ionization, energy & pressur tables
    wanted(EOS_TAB_FOR_ELE,EOS_TABVT_ZF) = .true.
    wanted(EOS_TAB_FOR_ION:EOS_TAB_FOR_ELE,EOS_TABVT_EN) = .true.
    wanted(EOS_TAB_FOR_ION:EOS_TAB_FOR_ELE,EOS_TABVT_PR) = .TRUE.
    call eos_tabReadIonmix4Tables (tableName,                        &
                                   wanted,                           &
                                   allTab(1)%tg(:)%td,               &
                                   allTab(1)%tg(EOS_TABVT_ZF)%table, &
                                   allTab(1)%tg(EOS_TABVT_EN)%table, &
                                   allTab(1)%tg(EOS_TABVT_PR)%table, & 
                                   allTab(1)%tg(EOS_TABVT_HC)%table, &
                                   allTab(1)%tg(EOS_TABVT_ENTR)%table)



    i = EOS_TABVT_ZF
    ndens = allTab(1)%tg(i)%td%ndens
    ntemp = allTab(1)%tg(i)%td%ntemp
    allocate(density(ndens))
    allocate(temperature(ntemp))
    allocate(ionization(ntemp,ndens))
    density     = allTab(1)%tg(i)%td%Densities
    temperature = allTab(1)%tg(i)%td%Temperatures
    ionization = allTab(1)%tg(i)%Table(EOS_TAB_FOR_ELE)%table
    ! print *, ionization

    solnVec = 0.
    solnVec(SUMY_MSCALAR) = 1./abar
    solnVec(TEST_SPEC) = 1.
    do d = 1, ndens
        do t = 1, ntemp
            nion = density(d)
            tion = temperature(t)
            tele = temperature(t)
            zbar = ionization(t,d)
            solnVec(DENS_VAR) = nion*abar/cond_navo
            solnVec(TEMP_VAR) = tion
            solnVec(TION_VAR) = tion
            solnVec(TELE_VAR) = tion
            solnVec(YE_MSCALAR) = zbar/abar

            call Conductivity(solnVec,isochoricCond,component=2)
            write(fileCond,*) nion, tion, isochoricCond
            write(*,*) nion, tion, isochoricCond

        end do
    end do
    close(fileCond)




    deallocate(allTab)

    11 FORMAT(4E12.6,',',4E12.6,',',4E12.6)

end subroutine Cond_unitTest
