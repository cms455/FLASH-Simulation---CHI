subroutine eos_tabReadSesameTables (tableName,              &
                                wanted,                     &
                                td,                         &
                                tbZF,tbEN,tbPR,tbHC,tbEntr)

  use Eos_data,         ONLY : eos_smallT

  use eos_tabData,      ONLY :  eos_useLogTables,           &
                                EOS_TAB_NCOMP,              &
                                EOS_TAB_NALLTAB,            &
                                EOS_TAB_FOR_ION,            &
                                EOS_TAB_FOR_ELE,            &
                                EOS_TAB_FOR_MAT,            &
                                EOS_TABVT_ZF,               &
                                EOS_TABVT_EN,               &
                                EOS_TABVT_PR,               &
                                eosT_tableGroupDescT,       &
                                eosT_oneVarTablePT
  use Driver_interface,  ONLY : Driver_abortFlash
  use Logfile_interface, ONLY : Logfile_stampMessage

  implicit none

#include "Flash.h"
#include "constants.h"
#include "Eos.h"

  logical,            intent (in) :: wanted(EOS_TAB_NCOMP,EOS_TAB_NALLTAB)
  type(eosT_tableGroupDescT),intent(inout) :: td(:)
  type(eosT_oneVarTablePT), pointer, dimension(:) :: tbZF,tbEN,tbPR,tbHC,tbEntr
  character (len=80), intent (in) :: tableName
  character (len=80) :: dummyLine
  logical :: needZFTable
  logical :: needENTables
  logical :: needPRTables
  logical :: fileExists, doread

  integer :: ntemp, ndens
  real, allocatable :: temperatures(:)
  real, allocatable :: densities(:)
  real, allocatable :: pressures(:, :)
  real, allocatable :: maxpress(:, :)
  real, allocatable :: maxenerg(:, :)
  integer :: fileUnit
  integer, allocatable :: minpos_p(:), minpos_e(:), newmin(:)
  integer :: notneededData
  integer :: step
  integer :: i,n,t,d,pd,pt,ilines
  integer :: CHECKPOINT1, CHECKPOINT2
  integer :: MATID, TBLID, NWDS
  integer :: LIN, ACT_POS, LOCK1
  integer :: ut_getFreeFileUnit
  
  real    :: dummyData
  real    :: log10DensityStep
  real    :: log10DensityFirst
  real    :: log10TemperatureStep
  real    :: log10TemperatureFirst
  real    :: maxTempStepFactor,maxDensStepFactor
  real    :: minTempStepFactor,minDensStepFactor
  real    :: nstepsDensity
  real    :: nstepsTemperature

  ! Conversion from eV to K:
  real, parameter :: K = 11604.5221
  real, parameter :: joule2erg = 1.0e7

  inquire (file = tableName , exist = fileExists)

  if (.not.fileExists) then
       call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: no SESAME file found')
  end if

  fileUnit = ut_getFreeFileUnit ()
  open (unit = fileUnit , file = tableName)
!
!
!   ...Read the temperature, density number of entries to construct grids. Abort the calculation,
!      if any of the grids is not found.
!
!
read(fileUnit, '(2X,3I6,60X)') MATID , TBLID , NWDS !! TABLE 101

PRINT *, 'MATID: ', MATID
PRINT *, 'TBLID: ', TBLID
PRINT *, 'NWDS: ', NWDS

CHECKPOINT1 = MATID
CHECKPOINT2 = TBLID

if ((CHECKPOINT2).eq.101) then
	PRINT *, 'Reading Table 101...'
    LIN = NWDS/80	!MM: is this correct?
    if (mod(NWDS,5) /= 0 ) then	!MM: changed ACT_POS to NWDS: unsure if correct. ACT_POS was not defined.
        LIN = LIN + 1
    end if 
do ilines = 1, LIN
    read(fileUnit, '(A80)')
end do
!   notneededData = NWDS
!   read (fileUnit,'(A1)') (dummyData, i = 1, notneededData)
else
    call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: Incompatible SESAME table arrangement')
end if

PRINT *, 'Table 101 completed.'

!! TABLE 102
read(fileUnit, '(2X,3I6,60X)') MATID , TBLID , NWDS

PRINT *, 'MATID: ', MATID
PRINT *, 'TBLID: ', TBLID
PRINT *, 'NWDS: ', NWDS

if ((MATID.eq.CHECKPOINT1).and.(TBLID.eq.(CHECKPOINT2 + 1))) then
	PRINT *, 'Reading Table 102...'
    LIN = NWDS/80
    if (mod(LIN,5) /= 0) then
        LIN = LIN + 1
    end if
do ilines = 1, LIN
    read(fileUnit, '(A80)')
end do
!   notneededData = NWDS
!   read (fileUnit,'(A1)') (dummyData, i = 1, notneededData)
else
    call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: Incompatible SESAME table arrangement')
end if

PRINT *, 'Table 102 completed.'

!! TABLE 201
read(fileUnit, '(2X,3I6,60X)') MATID , TBLID , NWDS

PRINT *, 'MATID: ', MATID
PRINT *, 'TBLID: ', TBLID
PRINT *, 'NWDS: ', NWDS

if ((MATID.eq.CHECKPOINT1).and.(TBLID.eq.(CHECKPOINT2 + 100))) then
	PRINT *, 'Reading Table 201...'
	read(fileUnit, '(A80)') !MM: skipping line for now
    !read(fileUnit, '(3E15.8,35X)') Z , A , RHO0     !! MIGHT BE UNNECESSARY (??)
else
    call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: Incompatible SESAME table arrangement')
end if

PRINT *, 'Table 201 completed.'

!**************************************************************
!everything under here has been added and not tested yet.
!! TABLE 301

read(fileUnit, '(2X,3I6,60X)') MATID , TBLID , NWDS

PRINT *, 'MATID: ', MATID
PRINT *, 'TBLID: ', TBLID
PRINT *, 'NWDS: ', NWDS

! START WITH DENSITIES' ARRAY.
if ((MATID.eq.CHECKPOINT1).and.(TBLID.eq.(CHECKPOINT2 + 200))) then
	PRINT *, 'Reading Table 301...'
	
	!fortran does not like the + symbol I think in the scientific notation.
    read(fileUnit, '(2E15.8)') nstepsDensity , nstepsTemperature
					
    ntemp = int(nstepsTemperature)
    ndens = int(nstepsDensity)
	
	PRINT *, 'Number of Temperatures: ', ntemp
	PRINT *, 'Number of Densities: ', ndens

    if (ntemp <= 0) then
        call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: no SESAME temperature grid found')
    end if

    if (ndens <= 0) then
        call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: no SESAME density grid found')
    end if

    allocate(temperatures(ntemp))
    allocate(densities(ndens))

    read(fileUnit, '(3E15.8,5X)') (densities(d), d=1,3)
    read(fileUnit, '(5E15.8,5X)') (densities(d), d=4,ndens)
	
	PRINT *, 'Read density array.'

! MOVE TO TEMPERATURES' ARRAY.
    ACT_POS = ndens + 3
    LOCK1 = mod(ACT_POS,5)
    select case(LOCK1)
        case (0)
            read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=1,ntemp)
        case (1)
            read(fileUnit, '(4E15.8,5X)') (temperatures(t), t=1,4)
            read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=5,ntemp)
        case (2)
            read(fileUnit, '(3E15.8,5X)') (temperatures(t), t=1,3)
            read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=4,ntemp)
        case (3)
            read(fileUnit, '(2E15.8,5X)') (temperatures(t), t=1,2)
            read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=3,ntemp)
        case (4)
            read(fileUnit, '(1E15.8,5X)') (temperatures(t), t=1,1)
            read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=2,ntemp)
    end select
	PRINT *, 'Read temperature array.'

! MOVE TO PRESSURE ARRAY:
	allocate(pressures(ndens,ntemp))

	ACT_POS = ACT_POS + ntemp
    LOCK1 = mod(ACT_POS,5)
    select case(LOCK1)
        case (0)
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d, t), d=1,ndens), t=1,ntemp)
        case (1)
            read(fileUnit, '(4E15.8,5X)') ((maxpress(d, t), d=1,4), t=1,1)
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d, t), d=5,ndens), t=1,ntemp)
        case (2)
            read(fileUnit, '(3E15.8,5X)') ((maxpress(d, t), d=1,3), t=1,1)
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d, t), d=4,ndens), t=1,ntemp)
        case (3)
            read(fileUnit, '(2E15.8,5X)') ((maxpress(d, t), d=1,2), t=1,1)
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d, t), d=3,ndens), t=1,ntemp)
        case (4)
            read(fileUnit, '(1E15.8,5X)') ((maxpress(d, t), d=1,1), t=1,1)
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d, t), d=2,ndens), t=1,ntemp)
    end select
	PRINT *, 'Read pressure array.'
	
end if 
end subroutine eos_tabReadSesameTables
