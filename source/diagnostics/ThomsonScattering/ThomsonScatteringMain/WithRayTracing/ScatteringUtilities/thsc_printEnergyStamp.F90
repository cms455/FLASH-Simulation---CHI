!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_printEnergyStamp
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

  use Driver_interface,        ONLY : Driver_abortFlash

  use ThomsonScattering_data,  ONLY : thsc_currentStepNumber,     &
                                      thsc_energyInTimestep,      &
                                      thsc_energyInTotal,         &
                                      thsc_energyOutTimestep,     &
                                      thsc_energyOutTotal,        &
                                      thsc_energyProfileFileUnit, &
                                      thsc_globalMe

  implicit none
   
#include "Flash.h"
#include "constants.h"

  real, intent (in) :: timeStep
  real, intent (in) :: timeSimulation

  logical, save :: firstTime = .true.

  integer :: fileUnit
!
!
!   ...Do the energy stamp printout only on the master processor.
!
!
  if (thsc_globalMe /= MASTER_PE) then
      return
  end if
!
!
!     ...Print the header if first time calling the routine.
!
!
  fileUnit = thsc_energyProfileFileUnit

  if (firstTime) then
      write (fileUnit,'(7a)') "#Step "              , &
                              "    Time (s)"        , &
                              "     dt (s) "        , &
                              "     Energy in (erg)", &
                              "    Energy out (erg)", &
                              "       dE in (erg)  ", &
                              "      dE out (erg)  "
      write (fileUnit,'(a)')  "#"
      firstTime = .false.
  end if
!
!
!     ...Print the energy stamp.
!
!
  write (fileUnit,'(i5,1x,2es12.4,4es20.10)') thsc_currentStepNumber, &
                                              timeSimulation,         &
                                              timeStep,               &
                                              thsc_energyInTotal,     &
                                              thsc_energyOutTotal,    &
                                              thsc_energyInTimestep,  &
                                              thsc_energyOutTimestep

!
!
!    ...Ready!
!
!  
  return
end subroutine thsc_printEnergyStamp
