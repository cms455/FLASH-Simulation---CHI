!!****f* source/physics/materialProperties/Thermoelectric/ThermoelectricMain/Constant/Thermoelectric_fullState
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
!!  Constant implementation for Thermoelectric tensor beta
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
  use Thermoelectric_data
  implicit none

  real, intent(in)  :: solnVec(NUNK_VARS)
  real, OPTIONAL, intent(out) :: betaPar
  real, OPTIONAL, intent(out) :: betaPerp
  real, OPTIONAL, intent(out) :: betaCross
  real, OPTIONAL, intent(out) :: betaNew

  if (present(betaPar)) betaPar = thel_constantParallel 
  if (present(betaPerp)) betaPerp = thel_constantPerpendicular
  if (present(betaCross)) betaCross = thel_constantCross
  if (present(betaNew)) betaNew = thel_constantNew

end subroutine Thermoelectric_fullState

