!!****if* source/Simulation/SimulationMain/magnetoHD/SZP/Simulation_data
!!
!! NAME
!!  Simulation_data
!!
!! SYNOPSIS
!!  Use Simulation_data
!!
!! DESCRIPTION
!!
!!  Store the simulation data
!!
!!
!!***
module Simulation_data

  implicit none

#include "constants.h"

  integer, save :: sim_meshMe

  !! *** Runtime Parameters *** !!
  real, save :: sim_fill_dens
  real, save :: sim_fill_tele
  real, save :: sim_fill_tion
  real, save :: sim_fill_trad
  real, save :: sim_fill_maxTemp
  real, save :: sim_fill_minTemp
  real, save :: sim_fill_ctr
  real, save :: sim_fill_sigma
  real, save :: sim_fill_minDens

  real, save :: sim_line_dens
  real, save :: sim_line_tele
  real, save :: sim_line_tion
  real, save :: sim_line_trad
  real, save :: sim_line_maxTemp
  real, save :: sim_line_minTemp
  real, save :: sim_line_ctr
  real, save :: sim_line_sigma
  real, save :: sim_line_minDens

  real, save :: sim_vacu_dens
  real, save :: sim_vacu_tele
  real, save :: sim_vacu_tion
  real, save :: sim_vacu_trad
  real, save :: sim_vacu_maxTemp
  real, save :: sim_vacu_minTemp

  integer, save :: sim_rhoType
  real, save :: sim_innerRadius
  real, save :: sim_thickness
  real, save :: sim_pert
  integer, save :: sim_seed

  real, save :: sim_trajOutputInterval
  real, save :: sim_trajOutputIntervalNearStag
  real, save :: sim_rNearStag

  logical, save :: sim_killdivb = .FALSE.
  real, save :: sim_smallX
  integer, save :: sim_geometry

  real, save :: sim_xmin
  real, save :: sim_xmax
  real, save :: sim_ymin
  real, save :: sim_ymax

  integer, save :: sim_globalMe
  integer, save :: sim_globalComm

  real, save :: sim_vacu_tradActual

end module Simulation_data
