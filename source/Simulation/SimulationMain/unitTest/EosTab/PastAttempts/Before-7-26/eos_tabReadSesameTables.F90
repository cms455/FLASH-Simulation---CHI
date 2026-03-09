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
  logical :: pressureCheck, energyCheck

  integer :: ntemp, ndens, lbnd
  real, allocatable :: temperatures(:)
  real, allocatable :: densities(:)
  real, allocatable :: pressures(:, :)
  real, allocatable :: energies(:, :)
  real, allocatable :: temp_array(:, :)
  real, allocatable :: maxpress(:, :)
  real, allocatable :: maxenerg(:, :)
  integer :: fileUnit
  integer, allocatable :: minpos_p(:), minpos_e(:), newmin(:)
  integer :: notneededData
  integer :: step
  integer :: i,j,n,t,d,pd,pt,ilines,BODY,REMN,CEIL,NEXT
  integer :: CHECKPOINT1, CHECKPOINT2
  integer :: MATID, TBLID, NWDS
  integer :: LIN, ACT_POS, LOCK1
  integer :: ut_getFreeFileUnit
  integer :: newTemp, lowerTempIndex, startingIndex

  real    :: dummyData, Z, A , RHO0, DUMMY1, DUMMY2, DUMMY3
  real    :: nstepsDensity
  real    :: nstepsTemperature
  real    :: log10DensityStep
  real    :: log10DensityFirst
  real    :: log10TemperatureStep
  real    :: log10TemperatureFirst
  real    :: maxTempStepFactor,maxDensStepFactor
  real    :: minTempStepFactor,minDensStepFactor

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
PRINT *, 'NWDS:  ', NWDS

CHECKPOINT1 = MATID
CHECKPOINT2 = TBLID

if ((CHECKPOINT2).eq.101) then
    PRINT *, 'Reading Table 101...'
    LIN = NWDS/80
    if (mod(NWDS,5) /= 0) then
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
PRINT *, 'NWDS:  ', NWDS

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
PRINT *, 'NWDS:  ', NWDS

if ((MATID.eq.CHECKPOINT1).and.(TBLID.eq.(CHECKPOINT2 + 100))) then
    PRINT *, 'Reading Table 201...'
    read(fileUnit, '(3E15.8,35X)') Z , A , RHO0
else
    call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: Incompatible SESAME table arrangement')
end if

PRINT *, 'Table 201 completed.'

!! TABLE 301
read(fileUnit, '(2X,3I6,60X)') MATID , TBLID , NWDS

print *, 'MATID: ', MATID
print *, 'TBLID: ', TBLID
print *, 'NWDS:  ', NWDS

! START WITH DENSITIES' ARRAY.
if ((MATID.eq.CHECKPOINT1).and.(TBLID.eq.(CHECKPOINT2 + 200))) then
    print *, 'Reading Table 301...'

    read(fileUnit, '(2E15.8)') nstepsDensity , nstepsTemperature

    ntemp = int(nstepsTemperature)
    ndens = int(nstepsDensity)

    print *, 'Number of Densities:    ', ndens
    print *, 'Number of Temperatures: ', ntemp

    if (ntemp <= 0) then
        call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: no SESAME temperature grid found')
    end if

    if (ndens <= 0) then
        call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: no SESAME density grid found')
    end if

    allocate(temperatures(ntemp))
    allocate(densities(ndens))
!!
!!    densities(1) = DUMMY1
!!    densities(2) = DUMMY2
!!    densities(3) = DUMMY3
!
!   ORIGINAL APPROACH:
!
!!    read(fileUnit, '(5E15.8,5X)') (densities(d), d=4,ndens)
!!
!!
!
!   NEW APPROACH:
!
    BACKSPACE fileUnit    !go back one line to reread the first denisity values.

    read(fileUnit, '(30X,3E15.8,5X)') (densities(d), d=1,3)    !30X will skip over the first two numbers
    read(fileUnit, '(5E15.8,5X)') (densities(d), d=4,ndens)

    PRINT *, 'PRINT density array.'
    do d = 1, ndens
        print *, (densities(d))
    end do

    PRINT *, 'END of density array.'

! MOVE TO TEMPERATURES' ARRAY.
    ACT_POS = ndens + 2
    LOCK1 = mod(ACT_POS,5)
!!    select case(LOCK1)
!!        case (0)
!!            read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=1,ntemp)
!!        case (1)
!!            read(fileUnit, '(4E15.8,5X)') (temperatures(t), t=1,4)
!!            read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=5,ntemp)
!!       case (2)
!!            read(fileUnit, '(3E15.8,5X)') (temperatures(t), t=1,3)
!!            read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=4,ntemp)
!!       case (3)
!!            read(fileUnit, '(2E15.8,5X)') (temperatures(t), t=1,2)
!!            read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=3,ntemp)
!!        case (4)
!!            read(fileUnit, '(1E15.8,5X)') (temperatures(t), t=1,1)
!!            read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=2,ntemp)
!!    end select
select case(LOCK1)
    case (0)
        !print *, 'new line'
        read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=1,ntemp)
    case (1)
        !print *, 'one offset'
        BACKSPACE fileUnit
        read(fileUnit, '(15X,4E15.8,5X)') (temperatures(t), t=1,4)
        read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=5,ntemp)
    case (2)
        !print *, 'two offset'
        BACKSPACE fileUnit
        read(fileUnit, '(30X,3E15.8,5X)') (temperatures(t), t=1,3)
        read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=4,ntemp)
    case (3)
        !print *, 'three offset'
        BACKSPACE fileUnit
        read(fileUnit, '(45X,2E15.8,5X)') (temperatures(t), t=1,2)
        read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=3,ntemp)
    case (4)
        !print *, 'four offset'
        BACKSPACE fileUnit
        read(fileUnit, '(60X,1E15.8,5X)') (temperatures(t), t=1,1)
        read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=2,ntemp)
end select

    PRINT *, 'NOW PRINT temperature array.'
    do t = 1, ntemp
        print *, (temperatures(t))
    end do

    PRINT *, 'END of temperature array.'

! MOVE TO PRESSURE ARRAY:

    ACT_POS = ACT_POS + ntemp
    LOCK1 = mod(ACT_POS,5)
    allocate(maxpress(ndens, ntemp))
    select case(LOCK1)
        case (0)
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d, t), d=1,ndens), t=1,ntemp)
        case (1)
            BACKSPACE fileUnit
            read(fileUnit, '(15X,4E15.8,5X)') ((maxpress(d, t), d=1,4), t=1,1)
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d, t), d=5,ndens), t=1,ntemp)
        case (2)
            BACKSPACE fileUnit
            read(fileUnit, '(30X,3E15.8,5X)') ((maxpress(d, t), d=1,3), t=1,1)
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d, t), d=4,ndens), t=1,ntemp)
        case (3)
            BACKSPACE fileUnit
            read(fileUnit, '(45X,2E15.8,5X)') ((maxpress(d, t), d=1,2), t=1,1)
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d, t), d=3,ndens), t=1,ntemp)
        case (4)
            BACKSPACE fileUnit
            read(fileUnit, '(60X,1E15.8,5X)') ((maxpress(d, t), d=1,1), t=1,1)
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d, t), d=2,ndens), t=1,ntemp)
    end select
!!        case (0)
!!            read (fileUnit,'(5E15.8,5X)') ((maxpress(d,t), d = 1,ndens), t = 1,ntemp)
!!        case (1)
!!            read(fileUnit, '(4E15.8,5X)') ((maxpress(d,t), d = 1,4), t = 1,1)
!!           read(fileUnit, '(5E15.8,5X)') ((maxpress(d,t), d = 5,ndens), t = 1,ntemp)
!!        case (2)
!!            read(fileUnit, '(3E15.8,5X)') ((maxpress(d,t), d = 1,3), t = 1,1)
!!            read(fileUnit, '(5E15.8,5X)') ((maxpress(d,t), d = 4,ndens), t = 1,ntemp)
!!        case (3)
!!            read(fileUnit, '(2E15.8,5X)') ((maxpress(d,t), d = 1,2), t = 1,1)
!!            read(fileUnit, '(5E15.8,5X)') ((maxpress(d,t), d = 3,ndens), t = 1,ntemp)
!!        case (4)
!!            read(fileUnit, '(1E15.8,5X)') ((maxpress(d,t), d = 1,1), t = 1,1)
!!            read(fileUnit, '(5E15.8,5X)') ((maxpress(d,t), d = 2,ndens), t = 1,ntemp)
    PRINT *, 'Read pressure array.'

!    do t = 1, ntemp
!        do n = 1, ndens
!            print *, (maxpress(n,t))
!        enddo
!    enddo

    ACT_POS = ACT_POS + (ndens * ntemp)
    LOCK1 = mod(ACT_POS,5)
    allocate(maxenerg(ndens, ntemp))
!!    select case(LOCK1)
!!        case (0)
!!           read (fileUnit,'(5E15.8,5X)') ((maxenerg(d,t), d = 1,ndens), t = 1,ntemp)
!!        case (1)
!!            read(fileUnit, '(4E15.8,5X)') ((maxenerg(d,t), d = 1,4), t = 1,1)
!!            read(fileUnit, '(5E15.8,5X)') ((maxenerg(d,t), d = 5,ndens), t = 1,ntemp)
!!        case (2)
!!            read(fileUnit, '(3E15.8,5X)') ((maxenerg(d,t), d = 1,3), t = 1,1)
!!            read(fileUnit, '(5E15.8,5X)') ((maxenerg(d,t), d = 4,ndens), t = 1,ntemp)
!!        case (3)
!!            read(fileUnit, '(2E15.8,5X)') ((maxenerg(d,t), d = 1,2), t = 1,1)
!!            read(fileUnit, '(5E15.8,5X)') ((maxenerg(d,t), d = 3,ndens), t = 1,ntemp)
!!        case (4)
!!            read(fileUnit, '(1E15.8,5X)') ((maxenerg(d,t), d = 1,1), t = 1,1)
!!            read(fileUnit, '(5E15.8,5X)') ((maxenerg(d,t), d = 2,ndens), t = 1,ntemp)
!!    end select
    select case(LOCK1)
        case (0)
            read(fileUnit, '(5E15.8,5X)') ((maxenerg(d, t), d=1,ndens), t=1,ntemp)
        case (1)
            BACKSPACE fileUnit
            read(fileUnit, '(15X,4E15.8,5X)') ((maxenerg(d, t), d=1,4), t=1,1)
            read(fileUnit, '(5E15.8,5X)') ((maxenerg(d, t), d=5,ndens), t=1,ntemp)
        case (2)
            BACKSPACE fileUnit
            read(fileUnit, '(30X,3E15.8,5X)') ((maxenerg(d, t), d=1,3), t=1,1)
            read(fileUnit, '(5E15.8,5X)') ((maxenerg(d, t), d=4,ndens), t=1,ntemp)
        case (3)
            !!print *, 'offset of 3 numbers'
            BACKSPACE fileUnit
            read(fileUnit, '(45X,2E15.8,5X)') ((maxenerg(d, t), d=1,2), t=1,1)
            read(fileUnit, '(5E15.8,5X)') ((maxenerg(d, t), d=3,ndens), t=1,ntemp)
        case (4)
            BACKSPACE fileUnit
            read(fileUnit, '(60X,1E15.8,5X)') ((maxenerg(d, t), d=1,1), t=1,1)
            read(fileUnit, '(5E15.8,5X)') ((maxenerg(d, t), d=2,ndens), t=1,ntemp)
    end select

    PRINT *, 'Read energy array.'

!    do t = 1, ntemp
!        do n = 1, ndens
!            print *, (maxenerg(n,t))
!        enddo
!    enddo

!Possible free energy array read in here, but for right now we don't need it. -MM

end if !end 301 table


!!    NEGATIVE CHECK
!    copied over from negative check subroutine.
!    For right now, the loops below search backwards for the first
!    instance of a negative value and saves the temperature index.


    i=0
    j=0
    lowerTempIndex = -1
    pressureCheck = .false.
    energyCheck = .false.

PRINT *, 'Searching for negatives...'
!Will loop through each table backwards until the start of the matrix
    do i = ntemp, 1, -1
        do j = ndens, 1, -1
            if ( maxpress(j,i) <= 0  .and. pressureCheck .eqv. .false. ) then
                pressureCheck = .true.
                lowerTempIndex = i    !save new lowest temp index
                exit     !once we find the first temp we can exit the loop since we are looping backwards through the loop.
            end if
            if ( maxenerg(j,i) <= 0 .and. energyCheck .eqv. .false. ) then
                energyCheck = .true.
                lowerTempIndex = i
                exit
            end if
        end do
    end do

if (lowerTempIndex == -1) then
    PRINT *, 'NO NEGATIVE was found in any table.'
end if

if (pressureCheck .or. energyCheck) then
    if (energyCheck) then
        PRINT *, 'First NEGATIVE was found in the ENERGY table at temperature index:', lowerTempIndex
    else
        PRINT *, 'First NEGATIVE was found in the PRESSURE table at temperature index:', lowerTempIndex
    end if
    PRINT *, 'Trimming tables now...'

!!  Cutting down array, can be written as a subroutine later.

    newTemp = ntemp - lowerTempIndex  !size of new ntemp
    startingIndex = lowerTempIndex + 1

    allocate(temp_array(ndens,newTemp))

    !Currenting cutting both the pressure & energy matrices, as well as the temperature array.
    temp_array(1:ndens, 1:newTemp) = maxpress(1:ndens, startingIndex:ntemp)
    maxpress(1:ndens, 1:newTemp) = temp_array(1:ndens, 1:newTemp)
    temp_array(1:ndens, 1:newTemp) = maxenerg(1:ndens, startingIndex:ntemp)
    maxenerg(1:ndens, 1:newTemp) = temp_array(1:ndens, 1:newTemp)

    temperatures(1:newTemp) = temperatures(startingIndex:ntemp)

    ntemp = newTemp

    PRINT *, 'Success, tables were trimmed.'
    PRINT *, 'New temperature size:', ntemp

end if !end of trimming tables

!!do n = 1, ndens
!!  do t = 1, ntemp
!!    print *, (maxpress(n,t))
!!  enddo
!!enddo

! MERGE EOS

end subroutine eos_tabReadSesameTables
