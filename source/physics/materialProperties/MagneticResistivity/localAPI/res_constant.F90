!!****if* source/physics/materialProperties/MagneticResistivity/localAPI/res_constant
!!
!! NAME
!!  res_constant
!!
!! SYNOPSIS
!!  call res_constant(real(in)    :: solnVec(NUNK_VARS),
!!                                     real(out)   :: resPar,
!!                            OPTIONAL,real(out) :: resPerp,
!!                            OPTIONAL,real(out) :: resCross)
!!
!! DESCRIPTION
!!
!! Constant resistivity stub implementation
!!
!! ARGUMENTS
!!
!!***

#include "Flash.h"
#include "constants.h"

subroutine res_constant(solnVec,resPar, resPerp, resCross)

  use MagneticResistivity_data  
  use MagneticResistivity_interface, ONLY: MagneticResistivity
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
  
  
end subroutine res_constant

