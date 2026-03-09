!!****if* source/Simulation/SimulationMain/magnetoHD/HallDriftWaves/Simulation_init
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


  call RuntimeParameters_get('sim_betaAmbient', sim_betaAmbient)
  call RuntimeParameters_get('sim_neAmbient', sim_neAmbient)
  call RuntimeParameters_get('sim_BxAmbient', sim_BxAmbient)
  call RuntimeParameters_get('sim_dBPert', sim_dBPert)
  call RuntimeParameters_get('sim_modeNumb', sim_modeNumb)
  call RuntimeParameters_get('killdivb',sim_killdivb)
  call RuntimeParameters_get('sim_Artwood',sim_Artwood)
  call RuntimeParameters_get('sim_x0',sim_x0)
  call RuntimeParameters_get('sim_dx0',sim_dx0)
  call RuntimeParameters_get('sim_sliceXloc',sim_sliceXloc)

   
end subroutine Simulation_init