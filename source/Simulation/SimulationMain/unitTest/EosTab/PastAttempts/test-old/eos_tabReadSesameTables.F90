!! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
!! *                                                                                                                               *
!! * HELLO USER,                                                                                                                   *
!! *                                                                                                                               *
!! * THIS IS A TEST.                                                                                                               *
!! *                                                                                                                               *
!! *                                                                                                                               *
!! * THE HEADER FORMAT IN A SESAME TABLE CAN BE READ AS FOLLOWS:                                               tryna               *
!! *                                                                                                             ⊂_ヽ
!! *    read(fileUnit,'(I2,I6,I6,I6,A4,I9,I9,I4,I34)')                                                          　 ＼＼ not
!! *                                                                                                            　　 ＼( ͡° ͜ʖ ͡°)
!! * INCLUDING BLANKS. IN ORDER, THE FORMAT READS SEQUENTIALLY:                                                 　　　 >　⌒ヽ
!! *                                                                                                            　　　/ 　 へ＼
!! * l-limit, MATID, TBLID, NWDS, buffer, DATE1, DATE2, VER, r-limit.                                           　　 /　　/　＼＼be
!! *                                                                                                            　　 ﾚ　ノ　　 ヽ_つ
!! * The left and right limits (l-limit, r-limit), and the buffer, are probably                                 　　/　/
!! * remnants of the punched-card era, yay.. For the acronyms, fear not; take a look here:                      　 /　/|
!! * https://www.lanl.gov/org/ddste/aldsc/theoretical/physics-chemistry-materials/_assets/docs/LAUR-92-3407.pdf 　(　(ヽ
!! * specifically in page 2 of §3, or 3-2 in the file (or page 18 of 43 in the pdf).                            　|　|、＼export
!! *                                                                                                            　| 丿 ＼ ⌒)
!! * Storing all these pieces of data isn't in our best interest. Consulting                                    　| |　 ) /
!! * https://web.stanford.edu/class/me200c/tutorial_77/17_format.html, it is                                    ノ )　　Lﾉ
!! * possible to skip unnecessary data entries in each header efficiently (?)                                  (_／controlled
!! * We may thus write a more compact command instead of the long line, and we begin with table 101.                               *
!! *                                                                                                                               *
!! * IT SHOULD BE REPEATED THAT THIS IS A TOY SUBROUTINE, A TEST, NOT THE FINAL ONE!                                               *
!! *                                                                                                                               *
!! * END OF LINE_                                                                                                                  *
!! *                                                                                                                               *
!! * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *

!! ARGUMENTS
!!
!!  tableName   : the name of the SESAME file
!!  indexZF     : table counting index where average ionization data will be placed
!!  indexEN     : table counting index where internal energy data will be placed
!!
!!***
subroutine eos_tabReadSesameTables (tableName,              &
                                wanted,                     &
                                td,                         &
                                tbZF,                       &
                                tbEN,                       &
                                tbPR)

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

  integer :: ntemp, ndens, lbnd
  real, allocatable :: temperatures(:)
  real, allocatable :: densities(:)
  real, dimension(:, :), allocatable :: maxpress
  real, dimension(:, :), allocatable :: pressure
  real, dimension(:, :), allocatable :: maxenerg
  real, dimension(:, :), allocatable :: energy
  integer :: fileUnit
  integer, allocatable :: minpos_p(:), minpos_e(:), newmin(:)
  integer :: notneededData
  integer :: step
  integer :: i,n,t,d,pd,pt,ilines
  integer :: CHECKPOINT1, CHECKPOINT2
  integer :: MATID, TBLID, NWDS
  integer :: LIN, ACT_POS, LOCK1
  integer :: nstepsDensity
  integer :: nstepsTemperature
  integer :: ut_getFreeFileUnit

  real    :: dummyData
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
PRINT *, 'NWDS: ', NWDS

CHECKPOINT1 = MATID
CHECKPOINT2 = TBLID

if ((CHECKPOINT2).eq.101) then
    PRINT *, 'Reading Table 101...'
    LIN = NWDS/80
    if (mod(ACT_POS,5).neq.0) then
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
    if (mod(LIN,5).neq.0) then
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
    read(fileUnit, '(3E15.8,35X)') Z , A , RHO0 , notneededData
else
    call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: Incompatible SESAME table arrangement')
end if

!! TABLE 301
read(fileUnit, '(2X,3I6,60X)') MATID , TBLID , NWDS

PRINT *, 'MATID: ', MATID
PRINT *, 'TBLID: ', TBLID
PRINT *, 'NWDS: ', NWDS

! START WITH DENSITIES' ARRAY.
if ((MATID.eq.CHECKPOINT1).and.(TBLID.eq.(CHECKPOINT2 + 200))) then
    read(fileUnit, '(2E15.8)') nstepsDensity , nstepsTemperature

    ntemp = int(nstepsTemperature)
    ndens = int(nstepsDensity)

    PRINT *, 'Number of Temperatures: ', ntemp
    PRINT *, 'Number of Densities: ', ndens

    if (nstepsTemperature.leq.0) then
        call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: no SESAME temperature grid found')
    end if

    if (nstepsDensity.leq.0) then
        call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: no SESAME density grid found')
    end if

    allocate(temperatures(ntemp))
    allocate(densities(ndens))

    read(fileUnit, '(3E15.8,5X)') (densities(d), d=1,3)
    read(fileUnit, '(5E15.8,5X)') (densities(d), d=4,ndens)

    PRINT *, 'Read density array.'
!
! LOGIC TAKEN FROM IONMIX4 TABLE READER, MIGHT NOT BE NEEDED:
!    log10DensityFirst = log10(densities(1))
!    minDensStepFactor = HUGE(minDensStepFactor)
!    maxDensStepFactor = 1
!    do d = 1,ndens-1
!        minDensStepFactor = min(maxDensStepFactor,densities(d+1)/densities(d))
!        maxDensStepFactor = max(maxDensStepFactor,densities(d+1)/densities(d))
!    end do
!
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
            read(fileUnit, '(1E15.8,5X)') (temperatures(t), t=1) !! ERROR
            read(fileUnit, '(5E15.8,5X)') (temperatures(t), t=2,ntemp)
    end select

! LOGIC TAKEN FROM IONMIX4 TABLE READER, MIGHT NOT BE NEEDED:
!    log10TemperatureFirst = log10(Temperatures(1))
!    minTempStepFactor = HUGE(minTempStepFactor)
!    maxTempStepFactor = 1
!    do t = 1,ntemp-1
!       if(temperatures(t) < eos_smallT) then
!          if(temperatures(t+1) > eos_smallT) &
!               minTempStepFactor = min(minTempStepFactor,temperatures(t+1)/eos_smallT)
!          maxTempStepFactor = max(maxTempStepFactor,temperatures(t+1)/eos_smallT)
!       else
!          minTempStepFactor = min(minTempStepFactor,temperatures(t+1)/temperatures(t))
!          maxTempStepFactor = max(maxTempStepFactor,temperatures(t+1)/temperatures(t))
!       end if
!    end do
!
!
!   ...Populate the maximum pressure & energy arrays,
!      and locate all NaN values.
!
!
    ACT_POS = ndens + ntemp + 3
    LOCK1 = mod(ACT_POS,5)
    allocate(maxpress(ndens, ntemp))
    select case(LOCK1)
        case (0)
            read (fileUnit,'(5E15.8,5X)') (maxpress(d,t), d = 1,ndens, t = 1,ntemp)
        case (1)
            read(fileUnit, '(4E15.8,5X)') ((maxpress(d,t), d = 1,4), t = 1,4))
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d,t), d = 5,ndens), t = 5,ntemp))
        case (2)
            read(fileUnit, '(3E15.8,5X)') ((maxpress(d,t), d = 1,3), t = 1,3))
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d,t), d = 4,ndens), t = 4,ntemp))
        case (3)
            read(fileUnit, '(2E15.8,5X)') ((maxpress(d,t), d = 1,2), t = 1,2))
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d,t), d = 3,ndens), t = 3,ntemp))
        case (4)
            read(fileUnit, '(1E15.8,5X)') ((maxpress(d,t), d = 1), t = 1))
            read(fileUnit, '(5E15.8,5X)') ((maxpress(d,t), d = 2,ndens), t = 2,ntemp))
    end select

    ACT_POS = ndens + ntemp + 3 + ndens * ntemp
    LOCK1 = mod(ACT_POS,5)
    allocate(maxenerg(ndens, ntemp))
    select case(LOCK1)
        case (0)
            read (fileUnit,'(5E15.8,5X)') ((maxenerg(d,t), d = 1,ndens), t = 1,ntemp))
        case (1)
            read(fileUnit, '(4E15.8,5X)') ((maxenerg(d,t), d = 1,4), t = 1,4))
            read(fileUnit, '(5E15.8,5X)') ((maxenerg(d,t), d = 5,ndens), t = 5,ntemp))
        case (2)
            read(fileUnit, '(3E15.8,5X)') ((maxenerg(d,t), d = 1,3), t = 1,3))
            read(fileUnit, '(5E15.8,5X)') ((maxenerg(d,t), d = 4,ndens), t = 4,ntemp))
        case (3)
            read(fileUnit, '(2E15.8,5X)') ((maxenerg(d,t), d = 1,2), t = 1,2))
            read(fileUnit, '(5E15.8,5X)') ((maxenerg(d,t), d = 3,ndens), t = 3,ntemp))
        case (4)
            read(fileUnit, '(1E15.8,5X)') ((maxenerg(d,t), d = 1), t = 1))
            read(fileUnit, '(5E15.8,5X)') ((maxenerg(d,t), d = 2,ndens), t = 2,ntemp))
    end select
!
!
!   ...Establish the *truncated* temperature and density grid for pressures
!      and read in the data.
!
!
    allocate(minpos_p(2))
    minpos_p = findloc(maxpress < 0, .TRUE., BACK = .TRUE.)
    allocate(minpos_e(2))
    minpos_e = findloc(maxenerg < 0, .TRUE., BACK = .TRUE.)
    allocate(newmin(2))
    if (minpos_e(2).ge.minpos_p(2)) then
        newmin = minpos_e(2)
    else
        newmin = minpos_p(2)
    end if

    lbnd = newmin + 1
    allocate(pressure(ndens, ntemp-newmin))
    allocate(energy(ndens, ntemp-newmin))


!!****
! call negativeCheck(maxpress, maxenerg, ndens, ntemp)
!!****


!
!
!   ...Slice and interpolate the data points now!
!
!
!
    ! SLICY SLICE
    pressure(:,:) = maxpress(:,lbnd:ntemp)
    energy(:,:) = maxenerg(:,lbnd:ntemp)

!!    call eos_tabFindTablePos(DAT1,DAT2,DAT3,DAT4,...) ! OR VARIATION THEREOF
!
!
!   ...What data structures do we need?
!
!
!
    needZFTable = wanted(EOS_TAB_FOR_ELE,EOS_TABVT_ZF)
    needENTables = ANY(wanted(EOS_TAB_FOR_ION:EOS_TAB_FOR_ELE,EOS_TABVT_EN))
    needPRTables = ANY(wanted(EOS_TAB_FOR_ION:EOS_TAB_FOR_ELE,EOS_TABVT_PR))
!
!
!   ...Established the requirements here for the data structures do we need!
!      Now we read in the *truncated* data in a FLASH-compatible format.
!
!
!!  if (needPRTables) then
!!
!!      td(EOS_TABVT_PR)%ntemp = nstepsTemperature
!!      td(EOS_TABVT_PR)%ndens = nstepsDensity
!!      if (.NOT.associated(td(EOS_TABVT_PR)%Temperatures)) then
!!         allocate(td(EOS_TABVT_PR)%Temperatures(ntemp))
!!      end if
!!      if (.NOT.associated(td(EOS_TABVT_PR)%Densities)) then
!!         allocate(td(EOS_TABVT_PR)%Densities(ndens))
!!      end if
!!
!!      do step = 1,nstepsDensity
!!         td(EOS_TABVT_PR)%Densities(step) = densities(step)
!!      end do
!!
!!      do step = 1,nstepsTemperature
!!         td(EOS_TABVT_PR)%Temperatures(step) = temperatures(step)
!!      end do
!!
!!      if (td(EOS_TABVT_PR)%isLog) then
!!         td(EOS_TABVT_PR)%Densities    (1:nstepsDensity)     = log10(td(EOS_TABVT_PR)%Densities    (1:nstepsDensity) )
!!         td(EOS_TABVT_PR)%Temperatures (1:nstepsTemperature) = log10(td(EOS_TABVT_PR)%Temperatures (1:nstepsTemperature) )
!!         do n = 1,EOS_TAB_NCOMP
!!            if (wanted(n,EOS_TABVT_PR)) tbPR(n)%isLogData = .TRUE.
!!         end do
!!      end if
!!
!!      do n=EOS_TAB_FOR_ION,EOS_TAB_FOR_ION+1
!!       doread = (n .LE. EOS_TAB_NCOMP)
!!         if (doread) doread = wanted(n,EOS_TABVT_PR)
!!         if (doread) then
!!            allocate(tbPR(n)%table(nstepsTemperature,nstepsDensity))
!!            read (fileUnit,'(4E12.6)') ((tbPR(n)%table(t,d), t = 1,nstepsTemperature), d = 1,nstepsDensity)
!!
!!            tbPR(n)%table(1:nstepsTemperature,1:nstepsDensity) = &
!!                 tbPR(n)%table(1:nstepsTemperature,1:nstepsDensity) * joule2erg
!!            if (tbPR(n)%isLogData) then
!!               tbPR(n)%table(1:nstepsTemperature,1:nstepsDensity) = &
!!                    log10(tbPR(n)%table(1:nstepsTemperature,1:nstepsDensity))
!!            end if
!!         else
!!            !   ...Skip not needed data from the SESAME file.
!!            notneededData =   nstepsDensity * nstepsTemperature
!!            read (fileUnit,'(4E12.6)') (dummyData, i = 1,notneededData)
!!         end if
!!      end do
!!  else
!!      !   ...Skip not needed data from the SESAME file.
!!      notneededData =   nstepsDensity * nstepsTemperature + 3
!!      read (fileUnit,'(5E15.8,5X)') (dummyData, i = 1,notneededData)
!!      read (fileUnit,'(5E15.8,5X)') (dummyData, i = 1,notneededData)
!!  end if
!!
! MOVE TO PRESSURES' ARRAY.
!!    ACT_POS = ndens + ntemp + 3
!!    LOCK1 = mod(ACT_POS,5)
!!    if ((LOCK1).eq.0) then
!!        read(fileUnit, '(5E15.8,5X)') ((pressures(pd,pt), pd=1,ndens),pt=1,ntemp)
!!    else if ((LOCK1).eq.1) then
!!        read(fileUnit, '(4E15.8,5X)') ((pressures(pd,pt), pd=1,4),pt=1,4)
!!        read(fileUnit, '(5E15.8,5X)') ((pressures(pd,pt), pd=5,ndens),pt=5,ntemp)
!!    else if ((LOCK1).eq.2) then
!!        read(fileUnit, '(3E15.8,5X)') ((pressures(pd,pt), pd=1,3),pt=1,3)
!!        read(fileUnit, '(5E15.8,5X)') ((pressures(pd,pt), pd=4,ntemp),pt=4,ntemp)
!!    else if ((LOCK1).eq.3) then
!!        read(fileUnit, '(2E15.8,5X)') ((pressures(pd,pt), pd=1,2),pt=1,2)
!!        read(fileUnit, '(5E15.8,5X)') ((pressures(pd,pt), pd=3,ntemp),pt=3,ntemp)
!!    else if ((LOCK1).eq.4) then
!!        read(fileUnit, '(1E15.8,5X)') ((pressures(pd,pt), pd=1),pt=1)
!!        read(fileUnit, '(5E15.8,5X)') ((pressures(pd,pt), pd=2,ntemp),pt=2,ntemp)
!!    end if
!!
!!else
!!    call Driver_abortFlash ('[eos_tabReadSesameTables] ERROR: Incompatible SESAME table arrangement')
!!end if

!! **** **** **** **** **** **** ****
!!
!!    all variable names are place holders right now until this is combined with the SESAME reader.
!!
!!        DESCRIPTION:
!!            Goes through a given Eos (electron, ion) and finds the greatest temperature point
!!            at which there are negative pressures OR energies OR free energies under that
!!            temperature point. Will return the temperature index where this occurs. That
!!            temperature index will then be used to cut down the Eos to exclude all negative values.
!!
!!
!!subroutine negativeCheck(pressure_array, energy_array, nDens, nTemp, nEntries)
!!
!!integer :: i
!!integer :: j
!!integer :: lowerTempIndex
!!
!!lowerTempIndex = -1
!!
!! !! Will loop through each table backwards until the start of the matrix
!!do i = nDens, 1, -1
!!    do j = nTemp, 1, -1
!!        if PRESSURE_POINT_PLACEHOLDER < 0 .OR. ENERGY_POINT_PLACEHOLDER < 0 then    !   use indices. Can we go through this tomorrow?
!!                                ! return j Here?
!!            lowerTempIndex = j  ! save new lowest temp index
!!            exit                ! once we find the first temp we can exit the loop since we are looping backwards through the loop.
!!        end if
!!    continue !! ENDDO ?
!!continue !! ENDDO ?
!!
!!return lowerTempIndex
!! !!If this returns -1, no negative points were found at all.
!!
!!end subroutine negativeCheck
!!
!! **** **** **** **** **** **** ****
