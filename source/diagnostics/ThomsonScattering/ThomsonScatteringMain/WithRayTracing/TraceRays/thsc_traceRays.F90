!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/TraceRays/thsc_traceRays
!!
!! NAME
!!
!!  thsc_traceRays
!!
!! SYNOPSIS
!!
!!  call thsc_traceRays (real    (in) :: timeStep,
!!                       logical (in) :: countRays,
!!                       logical (in) :: deflectRays,
!!                       logical (in) :: powerLossRays,
!!                       logical (in) :: depositEnergy,
!!                       logical (in) :: recordSpectrumRays)
!!
!! DESCRIPTION
!!
!!  Follows the collection of all Thomson rays at this stage through all blocks on the current
!!  processor and optionally deposits the energy of the laser rays in those blocks. This routine
!!  calls the appropriate subroutines according to the domain grid geometry specified.
!!
!! ARGUMENTS
!!
!!  timeStep           : Current time step
!!  countRays          : if true, the laser (I) / detector (S) rays are counted
!!  deflectRays        : if true, the laser (I) / detector (S) rays are deflected
!!  powerLossRays      : if true, the laser (I) / detector (S) rays lose power when traversing domain
!!  depositEnergy      : if true, the laser rays deposit their energy in the domain
!!  recordSpectrumRays : if true, the laser and detector spectrum ray properties are recorded
!!
!!***

subroutine thsc_traceRays (timeStep,         &
                           countRays,        &
                           deflectRays,      &
                           powerLossRays,    &
                           depositEnergy,    &
                           recordSpectrumRays) 

  use Driver_interface,       ONLY : Driver_abortFlash

  use thsc_interface,         ONLY : thsc_traceRays3DRec

  use ThomsonScattering_data, ONLY : thsc_gridGeometry, &
                                     thsc_rayCount

  implicit none

#include "ThomsonScattering.h"

  real,    intent (in) :: timeStep
  logical, intent (in) :: countRays
  logical, intent (in) :: deflectRays
  logical, intent (in) :: powerLossRays
  logical, intent (in) :: depositEnergy
  logical, intent (in) :: recordSpectrumRays
!
!
!     ...Check for any inconsistencies.
!
!
  if (countRays .and. depositEnergy) then
      call Driver_abortFlash ('[thsc_traceRays] ERROR: counting rays should not deposit ray energy!')
  end if

  if (countRays .and. recordSpectrumRays) then
      call Driver_abortFlash ('[thsc_traceRays] ERROR: counting rays should not record spectrum rays!')
  end if
!
!
!     ...Select the appropriate subroutine.
!
!
  if (thsc_rayCount > 0) then

      select case (thsc_gridGeometry)

      case (GRID_3DCARTESIAN)

        call thsc_traceRays3DRec (timeStep,         &
                                  countRays,        &
                                  deflectRays,      &
                                  powerLossRays,    &
                                  depositEnergy,    &
                                  recordSpectrumRays)

      case default

        call Driver_abortFlash ('[thsc_traceRays] ERROR: unknown geometry')

      end select

  end if
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_traceRays
