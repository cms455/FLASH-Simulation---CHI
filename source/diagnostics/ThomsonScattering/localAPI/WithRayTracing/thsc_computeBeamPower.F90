!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_computeBeamPower
!!
!! NAME
!!
!!  thsc_computeBeamPower
!!
!! SYNOPSIS
!!
!!  call thsc_computeBeamPower (real,    intent (in)  :: timeStep,
!!                              real,    intent (in)  :: timeSimulation,
!!                              integer, intent (in)  :: pulseNumber, 
!!                              real,    intent (out) :: beamPower)
!!
!! DESCRIPTION
!!
!!  Computes the average power of the Thomson scattering beam between the time frame:
!!
!!             timeSimulation --> timeSimulation + timeStep
!!
!!  from the pulse data supplied. Zero beam power is returned, if the time
!!  frame is outside the pulse defining time range.
!!
!! ARGUMENTS
!!
!!  timeStep       : current time step value
!!  timeSimulation : current simulation time
!!  pulseNumber    : pulse identification number
!!  beamPower      : the average beam power obtained
!!
!! NOTES
!!
!!***

subroutine thsc_computeBeamPower (timeStep, timeSimulation, pulseNumber, beamPower)

  implicit none

  real,    intent (in)  :: timeStep
  real,    intent (in)  :: timeSimulation
  integer, intent (in)  :: pulseNumber
  real,    intent (out) :: beamPower

  beamPower = 0.0

  return
end subroutine thsc_computeBeamPower
