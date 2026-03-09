!!****if* source/Simulation/SimulationMain/magnetoHD/HallDriftWaves/Simulation_data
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

  real,    save    ::  sim_betaAmbient, sim_neAmbient, sim_BxAmbient, sim_dBPert
  real,    save    ::  sim_Artwood, sim_x0, sim_dx0, sim_sliceXloc
  integer, save    ::  sim_modeNumb
  logical, save    ::  sim_killdivb

end module Simulation_data