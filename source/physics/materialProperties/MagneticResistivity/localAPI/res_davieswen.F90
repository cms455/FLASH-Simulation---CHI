!!****if* source/physics/materialProperties/MagneticResistivity/localAPI/res_davieswen
!!
!! NAME
!!  res_davieswen
!!
!! SYNOPSIS
!!  call res_davieswen(real(in)    :: solnVec(NUNK_VARS),
!!                                     real(out)   :: resPar,
!!                            OPTIONAL,real(out)   :: resPerp,
!!                            OPTIONAL,real(out)   :: resCross)
!!
!! DESCRIPTION
!!
!! Computes the Davies-Wen electron Magnetic Resistivities for all materials,
!! including those with Z > 1. Stub implementation.
!! ARGUMENTS
!!
!!   solnVec  :   solution state, a vector from UNK with all variables
!!   resPar   :   parallel component of Magnetic Resistivity
!!   resPerp :    perpendicular component of Magnetic Resistivity
!!   resCross :   cross component of Magnetic Resistivity
!!
!!***

#include "Flash.h"
#include "constants.h"  

subroutine res_davieswen(solnVec,resPar, resPerp, resCross)

  implicit none

  real, intent(in)  :: solnVec(NUNK_VARS)
  real, intent(out) :: resPar
  real, OPTIONAL, intent(out) :: resPerp
  real, OPTIONAL, intent(out) :: resCross

  resPar = 0.

  ! Ignore anisotropic effects
  if (present(resPerp)) resPerp = resPar
  if (present(resCross)) resCross = resPar
  
end subroutine res_davieswen
