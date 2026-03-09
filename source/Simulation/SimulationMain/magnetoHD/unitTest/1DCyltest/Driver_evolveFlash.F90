!!****if* source/Simulation/SimulationMain/magnetoHD/1DCyltest
!!
!! NAME
!!
!!  Driver_evolveFlash
!!
!! SYNOPSIS
!!
!!  Driver_evolveFlash ()
!!
!! DESCRIPTION
!!
!! Taken from proton imaging but this is the McBride Circuit model unitTest driver
!!
!! NOTES
!!
!!***

subroutine Driver_evolveFlash ()

  use Driver_data,       ONLY : dr_nstep, dr_dt, dr_simTime, dr_globalMe
  use Simulation_data,   ONLY : sim_printBlockVariables
  use Circuit_data, ONLY : circ_istackold, circ_iloadold, circ_vcold
  use Grid_interface,    ONLY : Grid_fillGuardCells, &
                                      Grid_getBlkData
  use IO_interface,      ONLY : IO_output,IO_outputFinal
  use Timers_interface,  ONLY : Timers_getSummary
  use Logfile_interface,   ONLY : Logfile_stamp, Logfile_close
  use Simulation_interface, ONLY: Simulation_adjustEvolution
  !use Checking
  use Simulation_data, ONLY : sim_nsteps 

#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"
  
  integer :: blockCount, i, n, unit, j
  integer :: blockList(MAXBLOCKS)
  integer                           :: temp
  integer,dimension(4)              :: prNum
  character(len=20)                 :: fileName
  logical endrun

  real :: rdata(20000), fdata(sim_nsteps), intrdata(sim_nsteps)
  real :: mydt, adt, dummy, chiSquared, errTol
  character(len=MAX_STRING_LENGTH) :: dummyChar
  integer :: j1, j2, jstart
  real :: mytime, atime, myj

   mydt = 1.e-7 / real(sim_nsteps)
   adt = 1.e-7 / real(20000)
   errTol = 1.e-1

  dr_simTime = 0.   !sets fake start time
  do i = 1, sim_nsteps
     call Circuit(mydt, mydt, dr_simTime)   !Calls the circuit model with our sudo timestep and time
     dr_simTime = dr_simTime + mydt      !steps the time up
  end do

  OPEN(UNIT = 7, FILE = "circuit.dat")
  READ(7,*) dummyChar
  do j = 1, sim_nsteps
     READ(7,*) dummy, fdata(j), dummy, dummy, dummy
  end do 
  CLOSE(7)

  OPEN(UNIT = 8, FILE = "perfection.txt")
  do j = 1, 20000
     READ(8,*) rdata(j), dummy
  end do 
  CLOSE(8)

  !! interpolate rdata to intrdata
  jstart = 2
  do i = 3, sim_nsteps+2
     mytime = mydt*real(i-2)
     do j = jstart, 20000
        atime = adt*real(j-1)
        if (mytime <= atime) then
           j2 = j
           j1 = j2 - 1
           myj = j1 + (mytime - adt*real(j1-1))/adt
           exit
        end if
     end do
     jstart = max(j1-1,2)
     intrdata(i-2) = rdata(j1) + (rdata(j2) - rdata(j1))*(myj - j1)
  end do

  chiSquared = 0.
  do j = 2, sim_nsteps
     chiSquared = chiSquared + abs(intrdata(j)-fdata(j))/abs(intrdata(j))
  end do
  chiSquared = chiSquared / real(sim_nsteps)


  temp = dr_globalMe
  do i = 1,4
      prNum(i)= mod(temp,10)
      temp = temp/10
  end do
  filename = "unitTest_"//char(48+prNum(4))//char(48+prNum(3))//&
                                  char(48+prNum(2))//char(48+prNum(1))
  
  open(2,file=fileName)
  write(2,'("P",I0)') dr_globalMe


  if (chiSquared .LT. errTol) then 
    write(2,'("McBride unitTest PASSED!  all results conformed with expected values.")')
    write(*,'("McBride unitTest PASSED!  all results conformed with expected values.")')
    call Logfile_stamp( "McBride unitTest PASSED!")
    write(2,*) '"chiSquared error" for this process: ', chiSquared
    if (dr_globalMe==MASTER_PE) &
         print *, '"chiSquared error" for the master process: ', chiSquared
  else 
    write(2,'("McBride unitTest FAILED!")')
    write(*,'("McBride unitTest FAILED!")')
    call Logfile_stamp( "McBride unitTest FAILED!")
    write(2,*) '"chiSquared error" for this process: ', chiSquared
    print *,   '"chiSquared error" for process',dr_globalMe,': ', chiSquared
  end if

  return
end subroutine Driver_evolveFlash





 
