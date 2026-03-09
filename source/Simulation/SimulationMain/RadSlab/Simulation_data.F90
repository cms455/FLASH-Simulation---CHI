!!****if* source/Simulation/SimulationMain/RadSlab/Simulation_data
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

  !! *** Runtime Parameters *** !!  
  real, save :: sim_targetRadius
  real, save :: sim_targetHeight
  real, save :: sim_vacuumHeight

  real,    save :: sim_rhoTarg  
  real,    save :: sim_teleTarg 
  real,    save :: sim_tionTarg 
  real,    save :: sim_tradTarg 
  real,    save :: sim_zminTarg
  integer, save :: sim_eosTarg

  real,    save :: sim_rhoCham  
  real,    save :: sim_teleCham 
  real,    save :: sim_tionCham 
  real,    save :: sim_tradCham 
  integer, save :: sim_eosCham  

  !! Radiation source runtime parameters:
  integer,    save :: sim_radSourceType
  real,       save :: sim_radSourceTMax
  real,       save :: sim_radSourceTMin
  real,       save :: sim_radSourceStart
  real,       save :: sim_radSourceStop
  real,       save :: sim_radSourcePeak
  real,       save :: sim_radSourceFWHM

  !! Radiation source local data:
  integer, save :: sim_nGroups
  integer, save :: sim_mgdDomainBC(6)

  logical, save :: sim_killdivb = .FALSE.
  real, save :: sim_smallX
  character(len=MAX_STRING_LENGTH), save :: sim_initGeom


end module Simulation_data


