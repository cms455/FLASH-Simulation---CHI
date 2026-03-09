!!****f* source/physics/materialProperties/Thermoelectric/Thermoelectric
!!
!! NAME
!!  Thermoelectric
!!
!! SYNOPSIS
!!  Thermoelectric(real,    intent(IN)  :: temp,
!!                      real,    intent(IN)  :: dens,
!!                      real,    intent(IN)  :: xn(NSPECIES),
!!                      OPTIONAL,real(out)   :: betaPar,
!!                      OPTIONAL,real(out)   :: betaPerp,
!!                      OPTIONAL,real(out)   :: betaCross
!!                      OPTIONAL,real(out)   :: betaNew)
!!
!! DESCRIPTION
!!  A stub implementation for Thermoelectric.
!!  Returns beta = 0.0 for all components
!!
!! ARGUMENTS
!!  temp       - Plasma temperature
!!  dens       - Plasma density
!!  xn         - Species
!!   betaPar   - parallel component of Thermoelectric tensor
!!   betaPerp  - perpendicular component of Thermoelectric tensor
!!   betaCross - cross component of Thermoelectric tensor
!!   betaNew   - new component of Thermoelectric tensor (can replace
!!                 betaPar-betaPerp in some cases)
!!
!!***

subroutine Thermoelectric(temp,dens,xn,betaPar,betaPerp,betaCross,betaNew)

#include "Flash.h"

  implicit none

  real, intent(IN) :: temp, dens
  real, intent(IN), dimension(NSPECIES) :: xn
  real, OPTIONAL, intent(out) :: betaPar
  real, OPTIONAL, intent(out) :: betaPerp
  real, OPTIONAL, intent(out) :: betaCross
  real, OPTIONAL, intent(out) :: betaNew

  ! Stub
  if (present(betaPar)) betaPar = 0.0
  if (present(betaPerp)) betaPerp = 0.0
  if (present(betaCross)) betaCross = 0.0
  if (present(betaNew)) betaNew = 0.0

  return
end subroutine Thermoelectric
