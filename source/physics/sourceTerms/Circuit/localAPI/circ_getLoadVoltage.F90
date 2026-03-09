!!****if* source/physics/sourceTerms/Circuit/localAPI/circ_getLoadVoltage
!!
!! NAME
!!  circ_getLoadVoltage
!!
!!
!! SYNOPSIS
!!  circ_getLoadVoltage(integer(IN) :: blkcnt,
!!                      integer(IN) :: blklst(blkcnt),
!!                         real(IN) :: stime,
!!                         real(IN) :: dtOld,
!!                      real(INOUT) :: Vt)
!!
!! DESCRIPTION
!!  Calculates induced load voltage for circuit model.
!!
!! This is a stub.
!!  
!!  
!! ARGUMENTS
!!  blkcnt - number of blocks
!!  blklist - block list
!!  stime - current simulation time
!!  dtOld - previous time step
!!  Vt    - induced target (load) voltage
!!
!!***

subroutine circ_getLoadVoltage(blkcnt, blklst, stime, dtOld, Vt)

#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"
  integer, intent(in) :: blkcnt
  integer, intent(in) :: blklst(blkcnt)
  real, intent(in) :: stime
  real, intent(in) :: dtOld
  real, intent(inout) :: Vt

  return
end subroutine circ_getLoadVoltage
