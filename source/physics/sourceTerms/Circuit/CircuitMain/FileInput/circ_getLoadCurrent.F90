!!****if* source/physics/sourceTerms/Circuit/CircuitMain/FileInput/circ_getLoadCurrent
!! NAME
!!
!!  circ_getLoadCurrent
!!
!!
!! SYNOPSIS
!!
!!   call Circuit(integer(IN) :: blockCount
!!                integer(IN) :: blockList
!!                   real(IN) :: stime, 
!!                   real(IN) :: dt, 
!!                   real(IN) :: Vt
!!                   real(OUT) :: IloadNew) 
!!
!! DESCRIPTION
!!  Calculates the current that is actually delivered to a load
!! in a Zpinch experiment with an open circuit input voltage
!!
!!  
!!
!! ARGUMENTS
!!
!!   stime -- current time (for step n)
!!   dt    -- current time step
!!   Vt    -- Target Voltage
!!  IloadNew -- load current at end of time step
!!
!!
!!***

subroutine circ_getLoadCurrent(stime, dt, Vt, IloadNew)
  use Circuit_data

#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"
  real, intent(in) :: dt, stime, Vt
  real, intent(OUT) :: IloadNew

  real :: current
  real :: myn, current_floor
  integer :: n, n1, n2
  logical :: fileExists
  integer :: fileUnit
  character(len=MAX_STRING_LENGTH) :: fName
  logical :: fExists  
  integer :: fUnit
  integer :: ut_getFreeFileUnit
  real :: circ_peakCurr, circ_riseTime

  real :: mytime
  integer :: ntime
  logical, save :: firstCall = .true.
  logical, save :: firstCall2 = .true.
  integer, save :: npoints, nstart = 1

  if (.not. circ_useCircuit) return

  !! Runtime parameter circ_currFile is specified in par file, so user
  !! can name the input file whatever they want.
  if (firstCall) then
     !! Make sure current file exists
     inquire(file=circ_currFile, exist=fileExists)

     if (.not.fileExists) then
        call Driver_abortFlash ('[Circuit] ERROR: no current vs. time file found')
     end if

     !! Read in current vs. time data
     fileUnit = ut_getFreeFileUnit()
     open(unit=fileUnit, file=circ_currFile)

     !! When firstCall=.true., we read in npoints, then allocate those arrays
     !! from Circuit_data.F90, then read in data.
     npoints = 0
     do
        read(fileUnit,*, END = 10) 
        npoints = npoints + 1
     end do
     10	rewind fileUnit

     allocate(circ_timeArray(1:npoints))
     allocate(circ_currArray(1:npoints))

     do n=1, npoints
        read(fileUnit,*) circ_timeArray(n), circ_currArray(n)
     end do

     circ_timeArray(:) = circ_timeArray(:)*1.e-9       ! convert ns to s
     circ_currArray(:) = circ_currArray(:)*1.e6        ! convert MA to A

     !! Find maximum current and rise time
     circ_peakCurr = maxval(circ_currArray)
     circ_riseTime = circ_timeArray(maxloc(circ_currArray,1))

     close(fileUnit)
     firstCall = .false.
  end if

  !! Loop twice to get current at stime and stime+dt
  do ntime=1, 2
     mytime = stime + dt*(ntime-1)

     !! Locate position of time within data
     do n=nstart, npoints
        if (mytime < circ_timeArray(n)) then
           n2 = n
           n1 = n2 - 1
           myn = n1 + (mytime - circ_timeArray(n1))/(circ_timeArray(n2)-circ_timeArray(n1))
           nstart = max(n1-1,1)
           exit
        elseif (mytime >= circ_timeArray(npoints)) then
           !! This effectively flattens the current profile to
           !! remain at the last value at n = npoints
           n2 = npoints
           n1 = n2 - 1
           myn = n2
        end if
     end do

     !! Perform linear interpolation to get current
     current_floor = 0.0
     current = circ_currArray(n1) + (circ_currArray(n2) - circ_currArray(n1))*(myn - n1)
     current = max(current,current_floor)   ! ensures current is >= 0. 

     !! Store current in globally-accessible variable
     if (ntime == 1) circ_IloadOld = current
     if (ntime == 2) IloadNew = current
  end do



  return

end subroutine circ_getLoadCurrent 
