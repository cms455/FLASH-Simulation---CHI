!!****if* source/Simulation/SimulationMain/unitTest/ThomsonScattering/NoRayTracing/sim_doAnalysis
!!
!!  NAME 
!!
!!   sim_doAnalysis
!!
!!  SYNOPSIS
!!
!!   sim_doAnalysis (logical (out) :: perfect)
!!
!!  DESCRIPTION
!!
!!   This routine performs the analysis on the Thomson scattering unit test.
!!
!! ARGUMENTS
!!
!!  perfect : the success indicator for the simulation
!!
!!***

subroutine sim_doAnalysis (perfect)

  use Simulation_data,             ONLY : sim_globalComm, &
                                          sim_globalMe

  use Driver_interface,            ONLY : Driver_abortFlash

#include "Flash_mpi_implicitNone.fh"

#include "ThomsonScattering.h"
#include "Flash.h"
#include "constants.h"

  logical, intent (out) :: perfect

  integer  :: error
!
!
!        The 'perfect' indicator will be set initially to true as a default on all
!        processors. Only the master processor perfroms the testing and has thus the
!        possibility to change its status to false. The logical status of this indicator
!        will be broadcast from the master to all processors after the analysis has been
!        performed.
!
!
  perfect = .true.

  if (sim_globalMe == MASTER_PE) then
      ! place test here
  end if
!
!
!     ...Broadcast the 'perfect' indicator.
!
!
  call MPI_Bcast (perfect,        &
                  1,              &
                  MPI_LOGICAL,    &
                  MASTER_PE,      &
                  sim_globalComm, &
                  error           )
!
!
!     ...Ready!
!
!
  return
end subroutine sim_doAnalysis
