!!****if* source/physics/sourceTerms/EnergyDeposition/EnergyDepositionMain/Laser/LaserRayTrace/CubicInterpolation/ed_traceRays3DCyl
!!
!! NAME
!!
!!  ed_traceRays3DCyl
!!
!! SYNOPSIS
!!
!!  call ed_traceRays3DCyl (real, intent (in) :: timeStep)
!!
!! DESCRIPTION
!!
!!  Processes all rays on the collection of blocks on the current processor for
!!  3D cylindrical geometries. On exit, each ray has either:
!!
!!            i)  reached a different (yet unknown) block
!!           ii)  has been absorbed -> is nonexistent
!!          iii)  has reached the domain boundary and exited -> is nonexistent.
!!
!! ARGUMENTS
!!
!!  timeStep : Current timestep value
!!
!! NOTES
!!
!!  The use of threading is possible for tracing the rays through each block. 
!!
!!***

subroutine ed_traceRays3DCyl (timeStep)

  use Driver_interface, ONLY : Driver_abortFlash

  implicit none

#include "constants.h"
#include "Flash.h"
#include "EnergyDeposition.h"

  real, intent (in) :: timeStep
!
!
!     ...Currently no cubic interpolation implementation.
!
!
  call Driver_abortFlash ("ed_traceRays3DCyl: Currently no Cubic Interpolation Code! ")
!
!
!     ...Ready!
!
!
  return
end subroutine ed_traceRays3DCyl
