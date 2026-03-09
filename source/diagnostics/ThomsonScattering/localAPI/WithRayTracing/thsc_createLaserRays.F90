!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_createLaserRays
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

  implicit none

  integer, intent (in) :: laserBeam
  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeStep
  real,    intent (in) :: timeSimulation

  return
end subroutine thsc_createLaserRays
