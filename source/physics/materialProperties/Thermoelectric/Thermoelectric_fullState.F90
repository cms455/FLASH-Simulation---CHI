!!****f* source/physics/materialProperties/Thermoelectric/Thermoelectric_fullState
!!
!! NAME
!!  Thermoelectric_fullState
!!
!! SYNOPSIS
!!  call Thermoelectric_fullState(real(in)    :: solnVec(NUNK_VARS),
!!                            OPTIONAL,real(out)   :: betaPar,
!!                            OPTIONAL,real(out)   :: betaPerp,
!!                            OPTIONAL,real(out)   :: betaCross
!!                            OPTIONAL,real(out)   :: betaNew)
!!
!! DESCRIPTION
!!
!!  The stub implementation returns beta = 0 for all components
!!
!! ARGUMENTS
!!
!!   solnVec   :   solution state, a vector from UNK with all variables
!!   betaPar   :   parallel component of Thermoelectric tensor
!!   betaPerp  :   perpendicular component of Thermoelectric tensor
!!   betaCross :   cross component of Thermoelectric tensor
!!   betaNew   :   new component of Thermoelectric tensor (can replace
!!                   betaPar-betaPerp in some cases)
!!
!!***

#include "Flash.h"

subroutine Thermoelectric_fullState(solnVec, betaPar, betaPerp, betaCross, betaNew)
  implicit none

  real, intent(in)  :: solnVec(NUNK_VARS)
  real, OPTIONAL, intent(out) :: betaPar
  real, OPTIONAL, intent(out) :: betaPerp
  real, OPTIONAL, intent(out) :: betaCross
  real, OPTIONAL, intent(out) :: betaNew

  ! Stub
  if (present(betaPar)) betaPar = 0.0
  if (present(betaPerp)) betaPerp = 0.0
  if (present(betaCross)) betaCross = 0.0
  if (present(betaNew)) betaNew = 0.0

end subroutine Thermoelectric_fullState

