!!****if* source/physics/sourceTerms/Circuit/CircuitMain/Constant/circ_getLoadCurrent
!!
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

  if (.not. circ_useCircuit) return

  current = circ_currConstant

  !! Store current in globally-accessible variable
  circ_IloadOld = current
  circ_IloadNew = current

  return

end subroutine circ_getLoadCurrent 
