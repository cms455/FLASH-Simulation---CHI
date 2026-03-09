!!****if* source/Simulation/SimulationMain/magnetoHD/MagDiff/Simulation_data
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
  character (len = MAX_STRING_LENGTH), save :: sim_solnFile

  real, save   :: sim_gamma
  real, save   :: sim_rhoinit, sim_tempinit, sim_bxinit, sim_byinit, sim_bzinit
  real, save   :: sim_xmax, sim_xmin
  real, save   :: sim_ymax
  integer, save :: sim_gaussComp
  integer, save :: sim_geometry

  !! Simulation variables
  real, save    :: sim_smallx, sim_smallP
  logical, save :: sim_gCell, sim_killdivb
  real, save    :: toffset, sim_BBackground
  real, save    :: res_constantPerpendicular

  integer, save :: sim_meshMe
end module Simulation_data
