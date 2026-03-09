!!****if* source/physics/sourceTerms/Circuit/localAPI/circ_fluxCalc
!!
!! NAME
!!  circ_fluxCalc
!!
!!
!! SYNOPSIS
!!  circ_fluxCalc(integer(IN) :: blkcnt,
!!                integer(IN) :: blklst(blkcnt),
!!                real(INOUT) :: fluxNew)
!!
!! DESCRIPTION
!!  Calculates magnetic flux for circuit model.
!!  Used to determine induced voltage.
!!
!! This is a stub.
!!  
!!  
!! ARGUMENTS
!!  blkcnt - number of blocks
!!  blklist - block list
!!  fluxNew - new magnetic flux 
!!
!!***

subroutine circ_fluxCalc(blkcnt, blklst, fluxNew)

#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"
  integer, intent(in) :: blkcnt
  integer, intent(in) :: blklst(blkcnt)
  real, intent(inout) :: fluxNew

  return
end subroutine circ_fluxCalc
