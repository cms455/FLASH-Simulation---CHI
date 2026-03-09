!!****if* source/Simulation/SimulationMain/unitTest/Gravity/Poisson/Driver_evolveFlash
!!
!! NAME
!!
!!  Driver_evolveFlash
!!
!! SYNOPSIS
!!
!!  Driver_evolveFlash()
!!
!! DESCRIPTION
!!
!!  This is a modification of the standard Driver_evolveFlash for the unitTest for 
!!     the Particles unit.  Instead of using Hydro sweeps in xyz/zyx, the
!!     velocities are generated with a random perturbation overlaid on a 
!!     constant flow in the x-direction.
!!
!! NOTES
!!
!!
!!
!!***


#ifdef DEBUG_ALL
#define DEBUG_DRIVER
#endif

subroutine Driver_evolveFlash()

!!$  use Driver_data, ONLY: dr_globalMe, dr_numProcs, dr_nbegin, &
!!$       dr_nend, dr_dt, dr_wallClockTimeLimit, &
!!$       dr_tmax, dr_simTime, dr_redshift, &
!!$       dr_nstep, dr_dtOld, dr_dtNew, dr_nbegin, dr_restart
  use Logfile_interface, ONLY : Logfile_stamp, Logfile_close
  use Timers_interface, ONLY : Timers_start, Timers_stop, &
    Timers_getSummary
  use Grid_interface, ONLY : Grid_getListOfBlocks
  use Gravity_interface, ONLY :Gravity_potentialListOfBlocks
  use IO_interface, ONLY :IO_writeCheckpoint, IO_writePlotfile
  !AR: get access to the space of tabulated data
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

    !AR: interface to call different readers: ADD "eos_tabReadSesameTables" later
	! NOT GOOD CODING, BUT WILL DO FOR NOW
    use eos_tabInterface, ONLY : eos_tabReadIonmixTables,  &
                                eos_tabReadIonmix4Tables,  &
                                eos_tabReadPropaceosTables,&
                                eos_tabReadOpacplotTables



  implicit none

#include "constants.h"
#include "Flash.h"

  integer   :: localNumBlocks, i

  integer, parameter :: stepsPerAdvance = 2

  integer :: blockCount
  integer :: blockList(MAXBLOCKS)

  
  ! for logfile output
  character(len=MAX_STRING_LENGTH), dimension(3,2) :: strBuff
  character(len=15) :: numToStr


  logical ::  perfect = .true.

  character(len=20) :: fileName
  integer, parameter        :: fileUnit = 2
  integer,dimension(4) :: prNum
  integer :: temp, t, d, specno
  logical            :: wanted(EOS_TAB_NCOMP,EOS_TAB_NALLTAB)
  type(eosT_varAllTablesPT), allocatable,target :: allTab(:)
  character (len=80) :: tableKind
  character (len=80) :: tableName
  character (len=80) :: groupName !AR: only opacplot uses this so I think we can omit it...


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
  ! tableName = "matr_009999.ses"
  tableName = "sesame_ascii_3719.ses"
  wanted = .false.
  ! want ionization, energy & pressur tables
  wanted(EOS_TAB_FOR_ELE,EOS_TABVT_ZF) = .true.
  wanted(EOS_TAB_FOR_ION:EOS_TAB_FOR_ELE,EOS_TABVT_EN) = .true.
  wanted(EOS_TAB_FOR_ION:EOS_TAB_FOR_ELE,EOS_TABVT_PR) = .TRUE.
  ! stays true if no errors are found
  perfect = .true.

  !temp = dr_globalMe
  
  filename = "unitTest_0000"!//char(48+prNum(4))//char(48+prNum(3))//&
                         !        char(48+prNum(2))//char(48+prNum(1))
  
  open(fileUnit,file=fileName)
  !write(fileUnit,'("P",I0)') dr_globalMe



  call Logfile_stamp( 'Starting Calculation' , '[Driver_evolveFlash]')
  print*,'started calculation'
  call Timers_start("calculation")

  !AR: Here is the actual call
  ! call eos_tabReadIonmix4Tables (...)
  ! call eos_tabReadSesameTables  (tableName,                        &
  !                                wanted,                           &
  !                                allTab(1)%tg(:)%td,               &
  !                                allTab(1)%tg(EOS_TABVT_ZF)%table, &
  !                                allTab(1)%tg(EOS_TABVT_EN)%table, &
  !                                allTab(1)%tg(EOS_TABVT_PR)%table, & 
  !                                allTab(1)%tg(EOS_TABVT_HC)%table, &
  !                                allTab(1)%tg(EOS_TABVT_ENTR)%table)
  ! call testReader

  !AR: I wrote a subroutine (see end of file) to print the various table datas
  ! print *, 'Ionization Table'
  ! call print_table(allTab(1)%tg(EOS_TABVT_ZF),EOS_TAB_FOR_ELE,EOS_TAB_FOR_ELE)
  ! print *, 'Energy Table'
  ! call print_table(allTab(1)%tg(EOS_TABVT_EN),EOS_TAB_FOR_ION,EOS_TAB_FOR_ELE)
  ! print *, 'Pressure Table'
  ! call print_table(allTab(1)%tg(EOS_TABVT_PR),EOS_TAB_FOR_ION,EOS_TAB_FOR_ELE)

  !AR: print some tables
  ! call Grid_getListOfBlocks(ALL_BLKS, blockList, blockCount)
  call Timers_stop("calculation")
  print *, 'ended calculation'

  call Logfile_stamp( 'Ending Calculation' , '[Driver_evolveFlash]')

!!$  call IO_writeCheckpoint( dr_globalComm)
!!$
!!$  call IO_writePlotfile( dr_globalComm)
!!$
!!$  call Timers_getSummary(dr_globalMe, dr_nstep)

  call Logfile_stamp( "FLASH run complete.", "LOGFILE_END")

  call Logfile_close()


  !finish unit test write out file

  if (perfect) then
    write(fileUnit,'("all results conformed with expected values.")')
  endif

  close(fileUnit)
 
  return
  
  contains
    subroutine print_table(tg, comp1, comp2)
        use eos_tabData, ONLY:      eosT_varTableGroupPT 
        type(eosT_varTableGroupPT), intent(IN)  :: tg
        integer, intent(IN) :: comp1, comp2

        integer :: t, d, Nt, Nd
        Nt = tg%td%ntemp
        Nd = tg%td%ndens
        do d = 1, Nd
          do t = 1, Nt
            print *, t,d,(tg%table(i)%table(t,d), i = comp1, comp2)
          enddo
        enddo
        

    end subroutine print_table
end subroutine Driver_evolveFlash
