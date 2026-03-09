!!****if* source/Simulation/SimulationMain/unitTest/ProtonImaging/CircleDeflection/sim_doProtonImaging
!!
!!  NAME 
!!
!!   sim_launchBeam
!!
!!  SYNOPSIS
!!
!!   sim_launchBeam ()
!!
!!  DESCRIPTION
!!
!!   This routine performs the proton imaging.
!!
!! ARGUMENTS
!!
!!***

subroutine sim_doProtonImaging ()

  use Grid_interface,           ONLY : Grid_getListOfBlocks

  use ProtonImaging_interface,  ONLY : ProtonImaging

  implicit none

#include "Flash.h"
#include "constants.h"

  integer  :: blockCount
  integer  :: n

  real     :: timeSimulation
  real     :: timeStep

  integer  :: blockList (1:MAXBLOCKS)
!
!
!     ...Get the list of blocks on current processor.
!
!
  call Grid_getListOfBlocks (LEAF,   blockList, blockCount)
!
!
!     ...Call the main proton imaging routine.
!
!
  timeStep       = 1.350493978002298E-011       ! stepping time  = 1/10 crossing time
  timeSimulation = 0.0                          ! overall simulation time

  do n = 1,16
     call ProtonImaging (blockCount, blockList, timeStep, timeSimulation)
     timeSimulation = timeSimulation + timeStep
  end do
!
!
!     ...Ready!
!
!
  return
end subroutine sim_doProtonImaging
