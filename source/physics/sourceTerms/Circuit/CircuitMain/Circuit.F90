!!****if* source/physics/sourceTerms/Circuit/CircuitMain/Circuit
!!
!! NAME
!!
!!  Circuit
!!
!!
!! SYNOPSIS
!!
!!   call Circuit(real(IN) :: dt, 
!!                real(IN) :: dtOld, 
!!                real(IN) :: stime) 
!!
!! DESCRIPTION
!!  Calculates the current that is actually delivered to a load
!! in a Zpinch experiment with an open circuit input voltage
!!
!!  
!!
!! ARGUMENTS
!!
!!   dt    -- current time step
!!   dtOld -- previous time step
!!   stime -- current time (for step n)
!!
!!
!! NOTES
!!
!!***

subroutine Circuit(dt,dtOld,stime)
  use Circuit_data
  use Grid_interface, ONLY : Grid_getListOfBlocks
  use circ_interface, ONLY : circ_getLoadCurrent, circ_getLoadVoltage
#include "Flash_mpi_implicitNone.fh" 
#include "constants.h"
#include "Flash.h"

  real, intent(in) :: dt, dtOld, stime
  integer :: blockCount
  integer :: blockList(MAXBLOCKS)
  character(len=MAX_STRING_LENGTH) :: fName


  real :: Vt

  if (.not. circ_useCircuit) return

  call Grid_getListOfBlocks(LEAF,blockList,blockCount)


  !! We don't have a good way of getting Vt at time step n+1
  !! for a true backward Euler approach, so Vt is always at n
  circ_IloadOld = circ_IloadNew
  call circ_getLoadVoltage(blockCount, blockList, stime, dtOld, Vt)
  call circ_getLoadCurrent( stime, dt, Vt, circ_IloadNew)

  fName = 'circuit.dat'
  call circ_writeOutput(fName, stime, Vt)
  return

end subroutine Circuit
