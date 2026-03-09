!!****if* source/physics/materialProperties/MagneticResistivity/localAPI/res_vacuum
!!
!! NAME
!!  res_multitype
!!
!! SYNOPSIS
!!  call res_multitype(real(in)    :: solnVec(NUNK_VARS),
!!                    real(out)   :: resPar,
!!             OPTIONAL,real(out) :: resPerp,
!!             OPTIONAL,real(out) :: resCross)
!!
!! DESCRIPTION
!!
!! Check vacuum thresholds
!!
!! ARGUMENTS
!!
!!***

subroutine res_vacuum(solnVec,resPar, resPerp, resCross)
  
  use MagneticResistivity_data

#include "Flash.h"
#include "constants.h"
  
  implicit none

  real, intent(inout)  :: solnVec(NUNK_VARS)
  real, intent(inout) :: resPar
  real, OPTIONAL, intent(inout) :: resPerp
  real, OPTIONAL, intent(inout) :: resCross

  ! STUB
end subroutine res_vacuum

