!!****if* source/Simulation/SimulationMain/magnetoHD/Resistive/Simulation_adjustEvolution
!!
!! NAME
!!  Simulation_adjustEvolution
!!
!!
!! SYNOPSIS
!!  Simulation_adjustEvolution( integer(IN) :: blkcnt,
!!                              integer(IN) :: blklst(blkcnt),
!!                              integer(IN) :: nstep,
!!                              real(IN) :: dt,
!!                              real(IN) :: stime )
!!
!! DESCRIPTION
!!  This routine is called every cycle. It can be used to adjust
!!  the simulation while it is running.
!!  
!! ARGUMENTS
!!  blkcnt - number of blocks
!!  blklist - block list
!!  nstep - current cycle number
!!  dt - current time step length
!!  stime - current simulation time
!!
!!***
subroutine Simulation_adjustEvolution(blkcnt, blklst, nstep, dt, stime)

  use Grid_interface, ONLY : Grid_getBlkPtr, &
                             Grid_releaseBlkPtr

#include "constants.h"
#include "Flash.h"

  implicit none

  integer, intent(in) :: blkcnt
  integer, intent(in) :: blklst(blkcnt)
  integer, intent(in) :: nstep
  real, intent(in) :: dt
  real, intent(in) :: stime
  real, pointer, dimension(:,:,:,:) :: solnData
  integer :: blockID, i
  
  do i=1,blkcnt
     blockID = blklst(i)
     call Grid_getBlkPtr(blockID,solnData,CENTER)
     solnData(VELX_VAR,:,:,:) = 0.0
     solnData(VELY_VAR,:,:,:) = 0.0
     solnData(VELZ_VAR,:,:,:) = 0.0
     call Grid_releaseBlkPtr(blockID,solnData,CENTER)
  enddo  
  
end subroutine Simulation_adjustEvolution
