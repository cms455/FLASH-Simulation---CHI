!!****if* source/Simulation/SimulationMain/unitTest/Laser_RingOn3DCylCan/RadAcc/Simulation_data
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
!!  Stores the local data for the laser ring on a 3D cylindrical can unit test.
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
  integer, save :: sim_maxRingTicOccupation
  integer, save :: sim_minRingTicOccupation
  integer, save :: sim_numRaysExitedDomain
  integer, save :: sim_numRaysLaunched
  integer, save :: sim_refinementLevel
  integer, save :: sim_sumRingTicOccupation

  real,    save :: sim_beamFrequency
  real,    save :: sim_beamTargetRadius
  real,    save :: sim_beamWavelength
  real,    save :: sim_nc
  real,    save :: sim_nw
  real,    save :: sim_nuw
  real,    save :: sim_Tw
  real,    save :: sim_rmax
  real,    save :: sim_rmin
  real,    save :: sim_phimax
  real,    save :: sim_phimin
  real,    save :: sim_zmax
  real,    save :: sim_zmin
  real,    save :: sim_Z
  real,    save :: sim_minRelRadius
  real,    save :: sim_maxRelRadius
  real,    save :: sim_minRelSpeed
  real,    save :: sim_maxRelSpeed
  real,    save :: sim_minRelPower
  real,    save :: sim_maxRelPower
  real,    save :: sim_minRelRadiusErrorBar
  real,    save :: sim_maxRelRadiusErrorBar
  real,    save :: sim_minRelSpeedErrorBar
  real,    save :: sim_maxRelSpeedErrorBar
  real,    save :: sim_minRelPowerErrorBar
  real,    save :: sim_maxRelPowerErrorBar

  integer, parameter :: sim_refinementLevelMax  =  6
  real,    parameter :: sim_keV2Kelvin          =  11604505.

end module Simulation_data
