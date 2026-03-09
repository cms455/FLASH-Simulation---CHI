!!****if* source/Simulation/SimulationMain/magnetoHD/GEM_challenge/Simulation_data
!!
!! NAME
!!
!!  Simulation_data
!!
!! SYNOPSIS
!!
!!  use Simulation_data 
!!
!!  DESCRIPTION
!!
!!  Stores the local data for Simulation setup: HallWhistlerWaves
!!  
!! PARAMETERS
!!
!!  sim_pAmbient       Initial ambient pressure
!!  sim_rhoAmbient     Initial ambient density
!!  sim_rhoAmbient_delta Change in ambient density from x-axis to y-axis
!!  sim_rInit          Radial position of initial shock location
!!  sim_rFrac          Fraction of initial shock location outside of which we match the Sedov solution
!!  sim_xctr           Explosion center coordinates
!!  sim_yctr           Explosion center coordinates
!!  sim_zctr           Explosion center coordinates
!!
!!
!!***

module Simulation_data

  implicit none
#include "constants.h"

  !! *** Runtime Parameters *** !!

  real,    save    :: sim_rho, sim_Te, sim_Ti, sim_B0, sim_B1x, sim_B1y, sim_lambda, sim_rhoInf
  real,    save    :: sim_Lx, sim_Ly
  logical, save    :: sim_killdivb

end module Simulation_data