!!****if* source/Simulation/SimulationMain/unitTest/ThomsonScattering/WithRayTracing/sim_doThomsonScattering
!!
!!  NAME 
!!
!!   sim_doThomsonScattering
!!
!!  SYNOPSIS
!!
!!   sim_doThomsonScattering ()
!!
!!  DESCRIPTION
!!
!!   This routine runs the Thomson scattering.
!!
!! ARGUMENTS
!!
!!***

subroutine sim_doThomsonScattering ()

  use Grid_interface,               ONLY : Grid_getListOfBlocks
  use ThomsonScattering_interface,  ONLY : ThomsonScattering

  implicit none

#include "Flash.h"
#include "constants.h"

  integer  :: blockCount

  real     :: timeSimulation
  real     :: timeStep
  real     :: timeTotal

  integer  :: blockList (1:MAXBLOCKS)
!
!
!     ...Get the list of blocks on current processor.
!
!
  call Grid_getListOfBlocks (LEAF,   blockList, blockCount)
!
!
!     ...Call the main Thomson scattering routine. For the current unit test
!        do only 1 call of the Thomson scattering routine.
!
!
  timeTotal      = 1.0e-8        ! total simulation time
  timeStep       = 1.0e-8        ! stepping time > pulse time
  timeSimulation = 0.0           ! current simulation time

  do while (timeSimulation < timeTotal)
     call ThomsonScattering (blockCount, blockList, timeStep, timeSimulation)
     timeSimulation = timeSimulation + timeStep
  end do
!
!
!     ...Ready!
!
!
  return
end subroutine sim_doThomsonScattering
