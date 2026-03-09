!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere3Din2D/Simulation_initBlock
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
!!  Initializes the data for a specified block needed to test the X-ray imaging unit.
!!
!! ARGUMENTS
!!
!!  blockID : The block ID number to be initialized
!!
!!***

subroutine Simulation_initBlock (blockID)

  use Driver_interface,  ONLY : Driver_abortFlash

  implicit none

  integer, intent (in) :: blockID
!
!
!    ...Call the 2D cylindrical routine.
!
!
  call sim_initBlock2DCyl (blockID)
!
!
!    ...Ready!
!
!
  return
end subroutine Simulation_initBlock
