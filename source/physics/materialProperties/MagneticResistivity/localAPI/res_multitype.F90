!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/Multtype/res_multitype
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
!! Stub implementation of res_multitype 
!!
!! ARGUMENTS
!!
!!***

#include "Flash.h"

subroutine res_multitype(solnVec,resPar, resPerp, resCross)
  
  implicit none

  real, intent(in)  :: solnVec(NUNK_VARS)
  real, intent(out) :: resPar
  real, OPTIONAL, intent(out) :: resPerp
  real, OPTIONAL, intent(out) :: resCross

  ! Stub
  resPar = 0.0

  
  ! Ignore anisotropic effects
  if (present(resPerp)) resPerp = resPar
  if (present(resCross)) resCross = resPar
  
end subroutine res_multitype

