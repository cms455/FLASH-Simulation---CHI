!!****if* source/physics/sourceTerms/Circuit/localAPI/circ_emagCalc
!!
!! NAME
!!  circ_emagCalc
!!
!!
!! SYNOPSIS
!!  circ_emagCalc(integer(IN) :: blkcnt,
!!                integer(IN) :: blklst(blkcnt),
!!                real(INOUT) :: emagNew)
!!
!! DESCRIPTION
!!  Calculates magnetic energy for circuit model.
!!  Used to determine induced voltage.
!!
!! This is a stub.
!!  
!!  
!! ARGUMENTS
!!  blkcnt - number of blocks
!!  blklist - block list
!!  emagNew - new magnetic energy
!!
!!***

subroutine circ_emagCalc(blkcnt, blklst, emagNew)

#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"
  integer, intent(in) :: blkcnt
  integer, intent(in) :: blklst(blkcnt)
  real, intent(inout) :: emagNew

  return
end subroutine circ_emagCalc
