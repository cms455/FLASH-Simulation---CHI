!!****if* source/Simulation/SimulationMain/unitTest/ThomsonScattering/WithRayTracing/Simulation_data
!!
!! NAME
!!
!!  Simulation_data
!!
!! SYNOPSIS
!!
!!  use Simulation_data 
!!
!! DESCRIPTION
!!
!!  Stores the local data for the Thomson scattering unit test.
!!  
!!***

Module Simulation_data

  implicit none

#include "constants.h"

  character (len = MAX_STRING_LENGTH), save :: sim_baseName

  logical, save :: sim_printBlockVariables

  integer, save :: sim_geometry
  integer, save :: sim_globalComm
  integer, save :: sim_globalMe
  integer, save :: sim_refinementLevel

  real,    save :: sim_densitySUR
  real,    save :: sim_densityTSM
  real,    save :: sim_domainXmax
  real,    save :: sim_domainYmax
  real,    save :: sim_domainZmax
  real,    save :: sim_domainXmin
  real,    save :: sim_domainYmin
  real,    save :: sim_domainZmin
  real,    save :: sim_sphereTSMcenterX
  real,    save :: sim_sphereTSMcenterY
  real,    save :: sim_sphereTSMcenterZ
  real,    save :: sim_sphereTSMradius
  real,    save :: sim_tempSURelectrons
  real,    save :: sim_tempSURions
  real,    save :: sim_tempTSMelectrons
  real,    save :: sim_tempTSMions
  real,    save :: sim_velXSUR
  real,    save :: sim_velXTSM
  real,    save :: sim_velYSUR
  real,    save :: sim_velYTSM
  real,    save :: sim_velZSUR
  real,    save :: sim_velZTSM

  real,    parameter :: sim_eV2Kelvin = 11604.5221

end module Simulation_data
