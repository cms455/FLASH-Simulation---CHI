!!****if* source/Simulation/SimulationMain/unitTest/XYZneu_3D_BiPCGSTAB/Driver_evolveFlash
!!
!! NAME
!!
!!  Driver_evolveFlash
!!
!! SYNOPSIS
!!
!!  call Driver_evolveFlash()
!!
!! DESCRIPTION
!!
!!  This is the global driver specifically for a Poisson GridSolver  unit test.
!!  It opens a file for each of the processor that it is running
!!  on and call the Grid_unitTest with the file unit. The Grid_unitTest
!!  functions carries out the testing of the unit, and reports success or
!!  failure through a logical argument "perfect". Upon return from 
!!  Grid_unitTest, the Driver_evolveFlash function makes appropriate notification 
!!  in the file which the test suite can parse to determine if the test was
!!  successful.
!!
!!
!!***


#include "Flash.h"

subroutine Driver_evolveFlash()

  use Driver_data, ONLY: dr_globalMe, &
                         dr_nstep

  use Logfile_interface,ONLY : Logfile_stamp, Logfile_close
  use Timers_interface, ONLY : Timers_start, Timers_stop, &
                               Timers_getSummary

  use Grid_interface,    ONLY : Grid_unitTest,        &
                                Grid_getListOfBlocks

!!$  use Grid_interface,    ONLY : Grid_computeVarMean

  use IO_interface,      ONLY : IO_outputFinal

!!$  use RuntimeParameters_interface, ONLY: RuntimeParameters_get, &
!!$       RuntimeParameters_mapStrToInt

  
  
  implicit none

#include "constants.h"

  integer :: blockCount
  integer :: blockList(MAXBLOCKS)

!!$  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
!!$  real, pointer, dimension(:,:,:,:) :: solnData

!!$  ! for logfile output
!!$  character(len=MAX_STRING_LENGTH), dimension(3,2) :: strBuff

!!$  integer, dimension(6) :: bc_types, gr_PoissonBcTypes 
!!$  real, dimension(2,6)  :: bc_values
!!$  real poisfact

!!$  integer blkpoints, blkpointsaux
!!$  real L2_err, L2_erraux, Linf_err, Linf_erraux
  
!!$  integer TA(2),count_rate
!!$  real   ET
  
!!$  real meanPHI,meanPHIaux,meanANL,meanANLaux 

  logical ::  perfect

  character(len=20) :: fileName
  integer           :: fileUnit, ut_getFreeFileUnit
  integer,dimension(4) :: prNum
  integer :: temp,i


  ! stays true if no errors are found
  perfect = .true.


  ! Export to Tecplot:
  call Grid_getListOfBlocks(LEAF,blockList,blockCount)
  call outtotecplot(dr_globalMe,0.0,1.,1,0,0.0,blockList,blockCount,0)



  call Logfile_stamp('Entering evolution loop' , '[Driver_evolveFlash]')
  call Timers_start("evolution")

!!$  !Initialise to -1 to help us spot errors.
!!$  bc_types = -1
!!$
!!$  ! Retrieve Poisson solution Boundary Conditions for each face: 
!!$  call RuntimeParameters_get("xl_boundary_type", bcTypeStr(1))
!!$  call RuntimeParameters_get("xr_boundary_type", bcTypeStr(2))
!!$  if (NDIM >= 2) then
!!$     call RuntimeParameters_get("yl_boundary_type", bcTypeStr(3))
!!$     call RuntimeParameters_get("yr_boundary_type", bcTypeStr(4))
!!$  endif
!!$  if (NDIM == 3) then
!!$     call RuntimeParameters_get("zl_boundary_type", bcTypeStr(5))
!!$     call RuntimeParameters_get("zr_boundary_type", bcTypeStr(6))
!!$  endif
!!$
!!$  ! Boundary Conditions:
!!$  do eachBoundary = 1, 2*NDIM
!!$
!!$     call RuntimeParameters_mapStrToInt(bcTypeStr(eachBoundary), gr_PoissonBcTypes(eachBoundary))
!!$
!!$     select case(gr_PoissonBcTypes(eachBoundary))
!!$     case (PERIODIC)
!!$        bc_types(eachBoundary)  = GRID_PDE_BND_PERIODIC
!!$        if (dr_globalMe .eq. 0) write(*,*) eachBoundary,'GRID_PDE_BND_PERIODIC'
!!$     case (OUTFLOW)
!!$        bc_types(eachBoundary)  = GRID_PDE_BND_NEUMANN
!!$        if (dr_globalMe .eq. 0) write(*,*) eachBoundary,'GRID_PDE_BND_NEUMANN'
!!$     case (DIRICHLET)
!!$        bc_types(eachBoundary)  = GRID_PDE_BND_DIRICHLET
!!$        if (dr_globalMe .eq. 0) write(*,*) eachBoundary,'GRID_PDE_BND_DIRICHLET'
!!$     case default
!!$           write(*,*) 'In DriverEvolveFlash: Poisson Problem Boundary Condition not supported'
!!$           call Driver_abortFlash('BCs unsupported')
!!$     end select
!!$  enddo
!!$
!!$
!!$  bc_values(1,:) = 0.
!!$  bc_values(2,:) = -1.
!!$
!!$
!!$  ! Call Poisson Solver
!!$  if (dr_globalMe .eq. 0) write(*,*) 'Into Grid Solve Poisson ..'
!!$
!!$
!!$  call mpi_barrier(MPI_COMM_WORLD,ierr)
!!$  if (dr_globalMe .eq. 0) CALL SYSTEM_CLOCK(TA(1),count_rate)  

  temp = dr_globalMe

  do i = 1,4
     prNum(i)= mod(temp,10)
     temp = temp/10
  end do
  filename = "unitTest_"//char(48+prNum(4))//char(48+prNum(3))//&
                                 char(48+prNum(2))//char(48+prNum(1))

  fileUnit = ut_getFreeFileUnit()
  open(fileUnit,file=fileName)
  write(fileUnit,'("P",I0)') dr_globalMe

  if (dr_globalMe .eq. 0) print *, "Preparing to call Grid_unitTest"
  call Grid_unitTest(fileUnit,perfect)
  if (dr_globalMe .eq. 0)   print *, "Returned from Grid_unitTest"


  if (perfect) then
    write(fileUnit,'("all results conformed with expected values.")')
  else
    write(fileUnit,'("test failed.")')
  endif

!!$  poisfact = 1.0 
!!$  call Grid_solvePoisson(VPHI_VAR, VSRC_VAR, bc_types, bc_values, poisfact)
!!$
!!$
!!$  call mpi_barrier(MPI_COMM_WORLD,ierr)
!!$  if (dr_globalMe .eq. 0) then
!!$      CALL SYSTEM_CLOCK(TA(2),count_rate)
!!$      ET=REAL(TA(2)-TA(1))/count_rate
!!$      write(*,*) 'Poisson Solver time =',ET
!!$   endif
!!$
  call Timers_stop("evolution")
  call Logfile_stamp('Exiting evolution loop' , '[Driver_evolveFlash]')
!!$
!!$  ! Mean Phi
!!$  call Grid_computeVarMean(VPHI_VAR,meanPHI)
!!$  call Grid_computeVarMean(VANL_VAR,meanANL)
!!$
!!$
!!$  !! Errors.
!!$  call Grid_getLocalNumBlks(localNumBlocks)
!!$  call Grid_getListOfBlocks(LEAF,blockList,blockCount)
!!$
!!$  ! Check error in the solution:
!!$  L2_err = 0.
!!$  blkpoints = 0
!!$  Linf_err = 0.
!!$  do lb = 1,blockCount
!!$
!!$     blockID = blockList(lb)
!!$
!!$     ! Point to blocks center and face vars:
!!$     call Grid_getBlkPtr(blockID,solnData,CENTER)
!!$
!!$     ! Get Blocks internal limits indexes:
!!$     call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC) 
!!$
!!$     solnData(VERR_VAR,blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS),           &
!!$                       blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),           & 
!!$                       blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS))   =       &
!!$     abs(  solnData(VPHI_VAR,blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS),     &
!!$                             blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),     & 
!!$                             blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS))   - &
!!$           meanPHI                                                         - &
!!$           solnData(VANL_VAR,blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS),     &
!!$                             blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),     & 
!!$                             blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS))   )
!!$
!!$
!!$#ifdef FLASH_GRID_PARAMESH
!!$     if (lrefine(blockID) .eq. lrefine_max) then
!!$#endif
!!$ 
!!$     blkpoints = blkpoints + &
!!$                 (blkLimits(HIGH,IAXIS) - blkLimits(LOW,IAXIS) + 1) * &
!!$                 (blkLimits(HIGH,JAXIS) - blkLimits(LOW,JAXIS) + 1) * &
!!$                 (blkLimits(HIGH,KAXIS) - blkLimits(LOW,KAXIS) + 1)
!!$
!!$     ! L2 norm of error:
!!$     L2_err = L2_err + sum( solnData(VERR_VAR,blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS),           &
!!$                                              blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),           & 
!!$                                              blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS))**2.)
!!$
!!$     ! Linf norm of error:
!!$     Linf_err = max(Linf_err,maxval(solnData(VERR_VAR,blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS),   &
!!$                                              blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS),           & 
!!$                                              blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)) ))
!!$     
!!$#ifdef FLASH_GRID_PARAMESH
!!$     endif
!!$#endif
!!$
!!$     ! Release Pointer
!!$     call Grid_releaseBlkPtr(blockID,solnData,CENTER)
!!$
!!$  enddo  
!!$
!!$
!!$  ! Sum processors meanPHI
!!$  meanPHIaux = meanPHI
!!$  call MPI_Allreduce(meanPHIaux, meanPHI, 1, FLASH_REAL,&
!!$                     MPI_SUM, MPI_COMM_WORLD, ierr)
!!$
!!$  ! Sum processors meanANL
!!$  meanANLaux = meanANL
!!$  call MPI_Allreduce(meanANLaux, meanANL, 1, FLASH_REAL,&
!!$                     MPI_SUM, MPI_COMM_WORLD, ierr)
!!$  
!!$  ! Sum processors L2 norm of error squared
!!$  blkpointsaux = blkpoints
!!$  call MPI_Allreduce(blkpointsaux, blkpoints, 1, FLASH_INTEGER,&
!!$                     MPI_SUM, MPI_COMM_WORLD, ierr)
!!$
!!$  ! Sum processors L2 norm of error squared
!!$  L2_erraux = L2_err
!!$  call MPI_Allreduce(L2_erraux, L2_err, 1, FLASH_REAL,&
!!$                     MPI_SUM, MPI_COMM_WORLD, ierr)
!!$
!!$  ! Compute L2 norm for whole domain
!!$  L2_err = sqrt(1./real(blkpoints) * L2_err)
!!$
!!$  ! Sum processors Linf norm of error
!!$  Linf_erraux = Linf_err
!!$  call MPI_Allreduce(Linf_erraux, Linf_err, 1, FLASH_REAL,&
!!$                     MPI_MAX, MPI_COMM_WORLD, ierr)
!!$
!!$  if ( dr_globalMe .eq. 0) then
!!$     write(*,*) 'Mean Anl, Num=',meanANL,meanPHI     
!!$     write(*,*) 'L2 error = ',L2_err
!!$     write(*,*) 'Linf error = ',Linf_err
!!$     write(*,*) '############################################'
!!$  endif

  close(fileUnit)

  ! Export to Tecplot:
  call outtotecplot(dr_globalMe,0.0,1.,1,0,0.0,blockList,blockCount,0)

  ! Flash Output Routine:
  call Timers_start("io")
  call IO_output(dr_simTime,dr_dt,dr_nstep+1,dr_nbegin,endRun)
  call Timers_stop("io")

  call IO_outputFinal()
  call Timers_getSummary(dr_nstep)
  call Logfile_stamp("FLASH run complete.", "LOGFILE_END")
  call Logfile_close()

  return
  
end subroutine Driver_evolveFlash
