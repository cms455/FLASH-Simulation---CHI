!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/Constant/MagneticResistivity
!!
!! NAME
!!  MagneticResistivity
!!
!! SYNOPSIS
!!  call MagneticResistivity(real(in)    :: solnVec(NUNK_VARS),
!!                           real(out)   :: resPar,
!!                           OPTIONAL,real(out) :: resPerp,
!!                           OPTIONAL,real(out) :: resCross)
!!
!! DESCRIPTION
!!
!! Constant resistivity; wrapper for local api call
!!
!! ARGUMENTS
!!
!!***

#include "Flash.h"
#include "constants.h"

subroutine MagneticResistivity(solnVec,resPar, resPerp, resCross)

  use MagneticResistivity_data
  use res_interface, ONLY: res_constant
  implicit none

  real, intent(in)  :: solnVec(NUNK_VARS)
  real, intent(out) :: resPar
  real, OPTIONAL, intent(out) :: resPerp
  real, OPTIONAL, intent(out) :: resCross

  call res_constant(solnVec, resPar, resPerp, resCross)
  
end subroutine MagneticResistivity
