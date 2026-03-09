!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/BoneWater/Simulation_data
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
!!  Stores the local data for the X-ray imaging unit test.
!!  
!!***

Module Simulation_data

  implicit none

#include "constants.h"

  character (len = MAX_STRING_LENGTH), save :: sim_baseName

  logical, save :: sim_doCube
  logical, save :: sim_doSphere
  logical, save :: sim_printBlockVariables

  integer, save :: sim_globalComm
  integer, save :: sim_globalMe
  integer, save :: sim_globalNumProcs

  real,    save :: sim_centerX
  real,    save :: sim_centerY
  real,    save :: sim_centerZ
  real,    save :: sim_densityInside
  real,    save :: sim_densityOutside
  real,    save :: sim_domainXmax
  real,    save :: sim_domainXmin
  real,    save :: sim_domainYmax
  real,    save :: sim_domainYmin
  real,    save :: sim_domainZmax
  real,    save :: sim_domainZmin
  real,    save :: sim_objectRadius

end module Simulation_data
