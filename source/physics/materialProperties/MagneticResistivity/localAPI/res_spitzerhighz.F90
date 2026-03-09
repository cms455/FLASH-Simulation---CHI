!!****if* source/physics/materialProperties/MagneticResistivity/localAPI/res_spitzerhighz
!!
!! NAME
!!  res_spitzerhighz
!!
!! SYNOPSIS
!!  call res_spitzerhighz(real(in)    :: solnVec(NUNK_VARS),
!!                                     real(out)   :: resPar,
!!                            OPTIONAL,real(out)   :: resPerp,
!!                            OPTIONAL,real(out)   :: resCross)
!!
!! DESCRIPTION
!!
!! Computes the Spitzer electron Magnetic Resistivity for all materials,
!! including those with Z > 1. Stub implementation.
!!
!! ARGUMENTS
!!
!!   solnVec  :   solution state, a vector from UNK with all variables
!!   resPar   :   parallel component of Magnetic Resistivity
!!   resPerp  :   perpendicular component of Magnetic Resistivity
!!   resCross :   cross component of Magnetic Resistivity
!!
!!***

#include "Flash.h"
#include "constants.h"  


subroutine res_spitzerhighz(solnVec,resPar, resPerp, resCross)

  implicit none

  real, intent(in)  :: solnVec(NUNK_VARS)
  real, intent(out) :: resPar
  real, OPTIONAL, intent(out) :: resPerp
  real, OPTIONAL, intent(out) :: resCross

  ! Stub
  
  ! Ignore anisotropic effects
  if (present(resPerp)) resPerp = resPar
  if (present(resCross)) resCross = resPar
  
end subroutine res_spitzerhighz
