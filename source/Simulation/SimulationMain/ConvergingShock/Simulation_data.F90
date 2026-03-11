!!****if* source/Simulation/SimulationMain/ConvergingShock/Simulation_data
!!
!! NAME
!!  Simulation_data
!!
!! SYNOPSIS
!!  use Simulation_data
!!
!! DESCRIPTION
!!  Stores the local data for the Converging Shock simulation.
!!
!!***

module Simulation_data

  implicit none
#include "constants.h"
#include "Flash.h"

  real, parameter :: sim_pi = PI

  !! Runtime Parameters
  real, save :: sim_pAmbient, sim_rhoAmbient
  real, save :: sim_pShock, sim_rhoShock, sim_velShock
  real, save :: sim_rInit, sim_shockWidth
  real, save :: sim_xCenter, sim_yCenter, sim_zCenter
  real, save :: sim_gamma
  real, save :: sim_pInf
  real, save :: sim_smallX, sim_smallRho, sim_smallP, sim_smallT
  integer, save :: sim_nSubZones
  real, save :: sim_inSubZones, sim_inszd

  integer, save :: sim_meshMe

end module Simulation_data
