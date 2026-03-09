!!****if* source/Simulation/SimulationMain/magnetoHD/GEM_challenge/Simulation_init
!!
!! NAME
!!
!!  Simulation_init
!!
!!
!! SYNOPSIS
!!
!!  Simulation_init()
!!
!! DESCRIPTION
!!
!!  Initializes all the data specified in Simulation_data.
!!  It calls RuntimeParameters_get rotuine for initialization.
!!  Initializes initial conditions for 1D Hall Whistler waves 
!!  problem.
!!
!! ARGUMENTS
!!
!!   
!!
!! PARAMETERS
!!
!!  sim_pAmbient       Initial ambient pressure
!!  sim_rhoAmbient     Initial ambient density
!!
!!
!!***

subroutine Simulation_init()

  use Simulation_data 
  use Driver_interface, ONLY : Driver_abortFlash
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none

#include "constants.h"
#include "Flash.h"

  call RuntimeParameters_get('sim_rho',sim_rho)
  call RuntimeParameters_get('sim_Te',sim_Te)
  call RuntimeParameters_get('sim_Ti',sim_Ti)
  call RuntimeParameters_get('sim_B0',sim_B0)
  call RuntimeParameters_get('sim_B1x',sim_B1x)
  call RuntimeParameters_get('sim_B1y',sim_B1y)
  call RuntimeParameters_get('sim_lambda',sim_lambda)
  call RuntimeParameters_get('sim_rhoInf',sim_rhoInf)
  call RuntimeParameters_get('sim_Lx', sim_Lx)
  call RuntimeParameters_get('sim_Ly', sim_Ly)
  call RuntimeParameters_get('killdivb',sim_killdivb)

   
end subroutine Simulation_init