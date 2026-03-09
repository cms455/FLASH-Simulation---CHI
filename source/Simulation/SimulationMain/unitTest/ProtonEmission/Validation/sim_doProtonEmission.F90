!!****if* source/Simulation/SimulationMain/unitTest/ProtonEmission/Validation/sim_doProtonEmission
!!
!!  NAME 
!!
!!   sim_doProtonEmission
!!
!!  SYNOPSIS
!!
!!   sim_doProtonEmission ()
!!
!!  DESCRIPTION
!!
!!   This routine performs the proton emission.
!!
!! ARGUMENTS
!!
!!***

subroutine sim_doProtonEmission ()

  use Grid_interface,           ONLY : Grid_getListOfBlocks
  use ProtonEmission_interface, ONLY : ProtonEmission

  implicit none

#include "Flash.h"
#include "constants.h"

  integer  :: blockCount
  real     :: timeStep

  integer  :: blockList (1:MAXBLOCKS)
!
!
!     ...Get the list of blocks on current processor and call the
!        proton emission routine.
!
!
  call Grid_getListOfBlocks (LEAF,   blockList, blockCount)

  timeStep = 1.0

  call ProtonEmission (blockCount, blockList, timeStep)
!
!
!     ...Ready!
!
!
  return
end subroutine sim_doProtonEmission
