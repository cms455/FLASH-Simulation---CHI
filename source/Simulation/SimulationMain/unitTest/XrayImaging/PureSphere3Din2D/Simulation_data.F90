!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere3Din2D/Simulation_data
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

  logical, save :: sim_printBlockVariables

  integer, save :: sim_globalComm
  integer, save :: sim_globalMe
  integer, save :: sim_globalNumProcs

  real,    save :: sim_centerR
  real,    save :: sim_centerZ
  real,    save :: sim_densityDomain
  real,    save :: sim_densitySphere
  real,    save :: sim_domainRmax
  real,    save :: sim_domainRmin
  real,    save :: sim_domainZmax
  real,    save :: sim_domainZmin
  real,    save :: sim_radiusInnersphere    ! meaninful only for master processor
  real,    save :: sim_radiusOutersphere    ! meaninful only for master processor
  real,    save :: sim_sphereRadius

  real, allocatable :: sim_screenX  (:)
  real, allocatable :: sim_screenY  (:)
  real, allocatable :: sim_screenI  (:)

end module Simulation_data
