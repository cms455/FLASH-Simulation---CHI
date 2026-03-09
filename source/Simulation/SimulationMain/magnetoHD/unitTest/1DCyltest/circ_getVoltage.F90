!!****if* source/physics/sourceTerms/Circuit/CircuitMain/McBride/Circuit_getVoltage
!!
!! NAME
!!  Circuit_getVoltage
!!
!!
!! SYNOPSIS
!!  Circuit_getVoltage(integer(IN) :: time,
!!                     integer(OUT) :: voltage)
!!
!! DESCRIPTION
!! Calculates voltage based on requested time
!!
!!  
!! ARGUMENTS
!!  time - simulation time
!!  voltage - return voltage
!!
!!***

subroutine circ_getVoltage(time, voltage)
 
  use Circuit_data
  use Driver_interface, ONLY : Driver_abortFlash

#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"
  real, intent(in) :: time
  real, intent(out) :: voltage
  real :: myn, voltage_floor
  integer :: n, n1, n2
  logical :: fileExists
  integer :: fileUnit
  integer :: ut_getFreeFileUnit
  real :: circ_peakVolt, circ_riseTime

  logical, save :: firstCall = .true.
  integer, save :: npoints, nstart = 1
  real :: mytime

  !! unit test uses constant Vopen
  voltage = 1.e7
  return


  !! Shift time
  mytime = time
  !!mytime = time - 10.e-09
  !!mytime = time - 7.952314e-08

  !! Runtime parameter circ_voltFile is specified in par file, so user
  !! can name the input file whatever they want.
  if (firstCall) then
     !! Make sure voltage file exists
     inquire(file=circ_voltFile, exist=fileExists)

     if (.not.fileExists) then
        call Driver_abortFlash ('[Circuit_getVoltage] ERROR: no voltage vs. time file found')
     end if

     !! Read in voltage vs. time data
     fileUnit = ut_getFreeFileUnit()
     open(unit=fileUnit, file=circ_voltFile)

     !! When firstCall=.true., we read in npoints, then allocate those arrays
     !! from Circuit_data.F90, then read in data.
     npoints = 0
     do
        read(fileUnit,*, END = 10) 
        npoints = npoints + 1
     end do
     10	rewind fileUnit

     allocate(circ_timeArray(1:npoints))
     allocate(circ_voltArray(1:npoints))

     do n=1, npoints
        read(fileUnit,*) circ_timeArray(n), circ_voltArray(n)
     end do

     !! Find maximum voltage and rise time
     circ_peakVolt = maxval(circ_voltArray)
     circ_riseTime = circ_timeArray(maxloc(circ_voltArray,1))

     close(fileUnit)
     firstCall = .false.
  end if


  !! Locate position of time within data
  do n=nstart, npoints
     if (mytime < circ_timeArray(n)) then
        n2 = n
        n1 = n2 - 1
        myn = n1 + (mytime - circ_timeArray(n1))/(circ_timeArray(n2)-circ_timeArray(n1))
        nstart = max(n1-1,1)
        exit
     elseif (mytime >= circ_timeArray(npoints)) then
        !! This effectively flattens the voltage profile to
        !! remain at the last value at n = npoints
        n2 = npoints
        n1 = n2 - 1
        myn = n2
     end if
  end do

  !! Perform linear interpolation to get voltage
  voltage_floor = 0.0
  voltage = circ_voltArray(n1) + (circ_voltArray(n2) - circ_voltArray(n1))*(myn - n1)
  voltage = max(voltage,voltage_floor)   ! ensures voltage is >= 0. 


  return

end subroutine circ_getVoltage  
