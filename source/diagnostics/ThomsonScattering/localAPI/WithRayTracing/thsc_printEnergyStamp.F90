!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_printEnergyStamp
!!
!! NAME
!!
!!  thsc_printEnergyStamp
!!
!! SYNOPSIS
!!
!!  call thsc_printEnergyStamp (real, intent (in) :: timeStep,
!!                              real, intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Prints out the current energy statistics of the Thomson laser:
!!
!!        i) total laser energy pumped into the domain so far
!!       ii) total laser energy exiting the domain unused so far
!!      iii) laser energy pumped into the domain at the current timestep
!!       iv) laser energy exiting the domain unused at the current timestep
!!
!! ARGUMENTS
!!
!!  timeStep       : Current time step value
!!  timeSimulation : Current simulation time
!!
!! NOTES
!!
!!  Only the master processor writes to the energy profile file.
!!
!!***

subroutine thsc_printEnergyStamp (timeStep, timeSimulation)

  implicit none
   
  real, intent (in) :: timeStep
  real, intent (in) :: timeSimulation

  return
end subroutine thsc_printEnergyStamp
