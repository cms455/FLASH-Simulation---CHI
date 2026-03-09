!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_traceRays3DRec
!!
!! NAME
!!
!!  thsc_traceRays3DRec
!!
!! SYNOPSIS
!!
!!  call thsc_traceRays3DRec (real    (in) :: timeStep,
!!                            logical (in) :: countRays,
!!                            logical (in) :: deflectRays,
!!                            logical (in) :: powerLossRays,
!!                            logical (in) :: depositEnergy,
!!                            logical (in) :: recordSpectrumRays)
!!
!! DESCRIPTION
!!
!!  Processes all Thomson rays on the collection of blocks on the current processor
!!  for those geometries consisting formally of 3D rectangular grids (cartesian).
!!  On exit, each ray has either:
!!
!!            i)  reached a different (yet unknown) block
!!           ii)  has been absorbed -> is nonexistent
!!          iii)  has reached the domain boundary and exited -> is nonexistent.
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
!! NOTES
!!
!!  The use of threading is possible for tracing the rays through each block. 
!!
!!***

subroutine thsc_traceRays3DRec (timeStep,         &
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
end subroutine thsc_traceRays3DRec
