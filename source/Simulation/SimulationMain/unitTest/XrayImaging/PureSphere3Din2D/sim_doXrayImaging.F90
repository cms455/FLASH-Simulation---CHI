!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere3Din2D/sim_doXrayImaging
!!
!!  NAME 
!!
!!   sim_doXrayImaging
!!
!!  SYNOPSIS
!!
!!   sim_doXrayImaging ()
!!
!!  DESCRIPTION
!!
!!   This routine performs the X-ray imaging.
!!
!! ARGUMENTS
!!
!!***

subroutine sim_doXrayImaging ()

  use Grid_interface,        ONLY : Grid_getListOfBlocks
  use XrayImaging_interface, ONLY : XrayImaging

  implicit none

#include "Flash.h"
#include "constants.h"

  integer  :: blockCount
  real     :: timeStep, timeSimulation

  integer  :: blockList (1:MAXBLOCKS)
!
!
!     ...Get the list of blocks on current processor and call the
!        X-ray imaging routine.
!
!
  call Grid_getListOfBlocks (LEAF,   blockList, blockCount)

  timeStep       = 1.0
  timeSimulation = 0.0

  call XrayImaging (blockCount, blockList, timeStep, timeSimulation)
!
!
!     ...Ready!
!
!
  return
end subroutine sim_doXrayImaging
