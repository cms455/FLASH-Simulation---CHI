!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/BoneWater/sim_doAnalysis
!!
!! NAME 
!!
!!  sim_doAnalysis
!!
!! SYNOPSIS
!!
!!  sim_doAnalysis (logical (out) :: perfect)
!!
!! DESCRIPTION
!!
!!  This routine analyzes the X-ray imaging results.
!!
!! ARGUMENTS
!!
!!  perfect : the success indicator for the simulation
!!
!!***

subroutine sim_doAnalysis (perfect)

  use Simulation_Data,         ONLY : sim_baseName,   &
                                      sim_globalComm, &
                                      sim_globalMe
                                      
  use Driver_interface,        ONLY : Driver_abortFlash

#include "Flash_mpi_implicitNone.fh"

#include "Flash.h"
#include "constants.h"

  logical, intent (out) :: perfect

!  character (len = MAX_STRING_LENGTH) :: fileName

  integer :: error
!
!
!     ...The 'perfect' indicator will be set initially to false as a default on all
!        processors. Only the master processor performs the analysis and has thus the
!        possibility to change its status to true. The logical status of this indicator
!        will be broadcast from the master to all processors after the analysis has been
!        performed.
!
!
  perfect = .false.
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
