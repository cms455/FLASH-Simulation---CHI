!!****if* source/Simulation/SimulationMain/magnetoHD/AnisoCond/Simulation_data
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
  real, save   :: sim_rhoinit, sim_tempinit, sim_bxinit, sim_byinit, sim_bzinit

  !! Simulation variables
  real, save    :: sim_smallx, sim_smallP
  logical, save :: sim_gCell, sim_killdivb

  integer, save :: sim_meshMe
end module Simulation_data
