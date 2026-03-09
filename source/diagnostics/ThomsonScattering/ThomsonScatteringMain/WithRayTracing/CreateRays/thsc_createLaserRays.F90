!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/CreateRays/thsc_createLaserRays
!!
!! NAME
!!
!!  thsc_createLaserRays
!!
!! SYNOPSIS
!!
!!  call thsc_createLaserRays (integer, intent (in) :: laserBeam, 
!!                             integer, intent (in) :: blockCount, 
!!                             integer, intent (in) :: blockList (:), 
!!                             real,    intent (in) :: timeStep,
!!                             real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Generates Thomson scattering laser rays for a specific laser beam and places them in their initial
!!  blocks. This routine calls the appropriate subroutines according to the domain grid geometry specified.
!!
!! ARGUMENTS
!!
!!  laserBeam      : the laser beam ID
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!  timeStep       : current timestep value
!!  timeSimulation : current simulation time
!!
!!***

subroutine thsc_createLaserRays (laserBeam, blockCount, blockList, timeStep, timeSimulation)

  use Driver_interface,       ONLY : Driver_abortFlash
  use thsc_interface,         ONLY : thsc_createLaserRays3DRec
  use ThomsonScattering_data, ONLY : thsc_gridGeometry

  implicit none

#include "ThomsonScattering.h"

  integer, intent (in) :: laserBeam
  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeStep
  real,    intent (in) :: timeSimulation
!
!
!     ...Select the appropriate subroutine.
!
!
  select case (thsc_gridGeometry)

    case (GRID_3DCARTESIAN)

      call thsc_createLaserRays3DRec (laserBeam, blockCount, blockList, timeStep, timeSimulation)

    case default

      call Driver_abortFlash ('[thsc_createLaserRays] ERROR: unknown geometry')

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_createLaserRays
