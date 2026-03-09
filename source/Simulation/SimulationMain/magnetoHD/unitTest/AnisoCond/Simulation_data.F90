!!****if* source/Simulation/SimulationMain/magnetoHD/unitTest/AnisoCond/Simulation_data
!!
!! NAME
!!
!!  Simulation_data
!!
!! SYNOPSIS
!!
!!  Simulation_data()
!!
!! DESCRIPTION
!!
!!  Stores the local data for Simulation setup
!!
!!***

module Simulation_data

  implicit none

#include "constants.h"

  !! *** Runtime Parameters *** !!    
  real, save   :: sim_gamma
  real, save   :: sim_rhoinit, sim_tempinit, sim_bxinit, sim_byinit, sim_bzinit, sim_toff, sim_maxTol
  real, save    :: sim_xMin, sim_xMax, sim_yMin, sim_yMax, sim_zMin, sim_zMax

  !! Simulation variables
  real, save    :: sim_smallx, sim_smallP
  logical, save :: sim_gCell, sim_killdivb

  integer, save :: sim_meshMe

  real, save    :: sim_keV2kelvin
end module Simulation_data
