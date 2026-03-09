!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_traceRays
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

  implicit none

  real,    intent (in) :: timeStep
  logical, intent (in) :: countRays
  logical, intent (in) :: deflectRays
  logical, intent (in) :: powerLossRays
  logical, intent (in) :: depositEnergy
  logical, intent (in) :: recordSpectrumRays

  return
end subroutine thsc_traceRays
