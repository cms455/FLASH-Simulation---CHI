!!****if* source/Simulation/SimulationMain/magnetoHD/AlWire/Simulation_data
!!
!! NAME
!!
!!  Simulation_data
!!
!! SYNOPSIS
!!
!!  Simulation_data()
!!
!!  Stores the local data for Simulation setup: AlWire
!!
!!***

module Simulation_data

  implicit none
#include "constants.h"
  
  !! *** Runtime Parameters *** !!
  real, save    :: sim_gamma
  real, save    :: sim_smallP
  real, save    :: sim_xMin, sim_xMax, sim_yMin, sim_yMax, sim_zMin, sim_zMax

  logical, save :: sim_gCell, sim_killdivb

  integer, save :: sim_meshMe

  integer, save :: sim_probType
  real, save    :: sim_rWire
  real, save    :: sim_densWire
  real, save    :: sim_densVac
  
end module Simulation_data
