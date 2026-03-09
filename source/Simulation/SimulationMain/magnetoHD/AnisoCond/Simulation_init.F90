!!****if* source/Simulation/SimulationMain/magnetoHD/AnisoCond/Simulation_init
!!
!! NAME
!!
!!  Simulation_init
!!
!!
!! SYNOPSIS
!!
!!  call Simulation_init()
!!
!! ARGUMENTS
!!
!!  none
!!
!! DESCRIPTION
!!
!!  Initializes all the data specified in Simulation_data.
!!  It calls RuntimeParameters_get routine for initialization.
!!  Initializes initial conditions for a 2D version of the anisotropic conduction test problem.
!!
!!***

subroutine Simulation_init()

  use Simulation_data

  use Driver_interface, ONLY : Driver_getMype
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  use Logfile_interface, ONLY : Logfile_stamp

  implicit none

#include "constants.h"
#include "Flash.h"

  

  call Driver_getMype(MESH_COMM, sim_meshMe)

  call RuntimeParameters_get('smallx', sim_smallx)
  call RuntimeParameters_get('smallp', sim_smallP)
  call RuntimeParameters_get('gamma',  sim_gamma)
  call RuntimeParameters_get('rhoinit', sim_rhoinit)
  call RuntimeParameters_get('tempinit', sim_tempinit)
  call RuntimeParameters_get('bxinit', sim_bxinit)
  call RuntimeParameters_get('byinit', sim_byinit)
  call RuntimeParameters_get('bzinit', sim_bzinit)

  call RuntimeParameters_get('killdivb',  sim_killdivb)
  if (NDIM == 1) then
     sim_killdivb = .false.
  endif

  sim_gcell = .true.

end subroutine Simulation_init
