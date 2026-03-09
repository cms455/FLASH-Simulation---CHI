!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_updateEnergy
!!
!! NAME
!!
!!  thsc_updateEnergy
!!
!! SYNOPSIS
!!
!!  call thsc_updateEnergy ()
!!
!! DESCRIPTION
!!
!!  Collects and updates the energy in/out variables on the master processor from all the
!!  local processors.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!  On exit, only the master has the meaningful energy balance information.
!!
!!***

subroutine thsc_updateEnergy ()

  use Driver_interface,        ONLY : Driver_abortFlash

  use ThomsonScattering_data,  ONLY : thsc_energyInTimestep,      &
                                      thsc_energyInTotal,         &
                                      thsc_energyOutTimestep,     &
                                      thsc_energyOutTotal,        &
                                      thsc_globalComm,            &
                                      thsc_globalMe

#include "Flash_mpi_implicitNone.fh"
   
#include "Flash.h"
#include "constants.h"

  integer :: error

  real    :: energyLocal (1:2)
  real    :: energySum   (1:2)
!
!
!   ...Collect the local time step energies to total quantities on the master.
!
!
  energyLocal (1) = thsc_energyInTimestep
  energyLocal (2) = thsc_energyOutTimestep

  call MPI_Reduce (energyLocal,     &
                   energySum,       &
                   2,               &
                   FLASH_REAL,      &
                   MPI_Sum,         &
                   MASTER_PE,       &
                   thsc_globalComm, &
                   error            )
!
!
!   ...Update the accumulation variables only on the master.
!
!
  if (thsc_globalMe /= MASTER_PE) then
      thsc_energyInTimestep  = energySum (1)
      thsc_energyOutTimestep = energySum (2)
      thsc_energyInTotal     = thsc_energyInTotal  + thsc_energyInTimestep
      thsc_energyOutTotal    = thsc_energyOutTotal + thsc_energyOutTimestep
  end if
!
!
!    ...Ready!
!
!  
  return
end subroutine thsc_updateEnergy
