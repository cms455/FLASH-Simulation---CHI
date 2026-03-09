!!****if* source/Simulation/SimulationMain/RHD_Riemann2D/Simulation_init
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
!!
!! DESCRIPTION
!!
!!  Initializes all the parameters needed for a 2D Riemann problem.
!!
!! ARGUMENTS
!!
!!  
!!
!!***

subroutine Simulation_init()
  
  use Simulation_data
  use Driver_interface, ONLY : Driver_getMype
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  use Logfile_interface, ONLY : Logfile_stamp
  implicit none
#include "Flash.h"
#include "constants.h"

  
  call Driver_getMype(MESH_COMM, sim_meshMe)

  call RuntimeParameters_get('smallp', sim_smallP)
  call RuntimeParameters_get('smallx', sim_smallX) 
  call RuntimeParameters_get('gamma', sim_gamma)
  call Logfile_stamp( "initializing Sod problem",  &
       "[Simulation_init]")

  call RuntimeParameters_get('sim_dens1', sim_dens1)
  call RuntimeParameters_get('sim_velx1', sim_velx1)
  call RuntimeParameters_get('sim_vely1', sim_vely1)
  call RuntimeParameters_get('sim_pres1', sim_pres1)

  call RuntimeParameters_get('sim_dens2', sim_dens2)
  call RuntimeParameters_get('sim_velx2', sim_velx2)
  call RuntimeParameters_get('sim_vely2', sim_vely2)
  call RuntimeParameters_get('sim_pres2', sim_pres2)

  call RuntimeParameters_get('sim_dens3', sim_dens3)
  call RuntimeParameters_get('sim_velx3', sim_velx3)
  call RuntimeParameters_get('sim_vely3', sim_vely3)
  call RuntimeParameters_get('sim_pres3', sim_pres3)

  call RuntimeParameters_get('sim_dens4', sim_dens4)
  call RuntimeParameters_get('sim_velx4', sim_velx4)
  call RuntimeParameters_get('sim_vely4', sim_vely4)
  call RuntimeParameters_get('sim_pres4', sim_pres4)

  call RuntimeParameters_get('sim_x0', sim_x0)
  call RuntimeParameters_get('sim_y0', sim_y0)
  

end subroutine Simulation_init







