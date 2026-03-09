!!****if* source/Simulation/SimulationMain/unitTest/Laser_RingOn3DCylCan/AngAcc/Simulation_initBlock
!!
!! NAME
!!
!!  Simulation_initBlock
!!
!! SYNOPSIS
!!
!!  Simulation_initBlock (integer (in) :: blockID)
!!
!! DESCRIPTION
!!
!!  Initializes the data for a specified block needed to do the laser ring on a 3D
!!  cylindrical can problem.
!!
!! ARGUMENTS
!!
!!  blockID : The block ID number to be initialized
!!
!!***

subroutine Simulation_initBlock (blockID)

  use Driver_interface,  ONLY : Driver_abortFlash

  implicit none

#include "constants.h"
#include "Flash.h"

  integer, intent (in) :: blockID
!
!
!    ...Call the 3D cylindrical routine.
!
!
  call sim_initBlock3DCyl (blockID)
!
!
!    ...Ready!
!
!
  return
end subroutine Simulation_initBlock
