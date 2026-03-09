!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_createLaserRays3DRec
!!
!! NAME
!!
!!  thsc_createLaserRays3DRec
!!
!! SYNOPSIS
!!
!!  call thsc_createLaserRays3DRec (integer, intent (in) :: laserBeam, 
!!                                  integer, intent (in) :: blockCount,
!!                                  integer, intent (in) :: blockList (:),
!!                                  real,    intent (in) :: timeStep,
!!                                  real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Generates Thomson scattering laser rays for a specific laser beam and places them in their initial
!!  blocks for those geometries consisting formally of 3D rectangular grids (cartesian). On exit,
!!  laser rays hitting the domain boundary have been generated for the current processor. Their block
!!  IDs are not ordered because the rays are generated statistically inside the beam.
!!
!! ARGUMENTS
!!
!!  laserBeam      : the laser beam ID
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!  timeStep       : current timestep value
!!  timeSimulation : current simulation time
!!
!! NOTES
!!
!!***

subroutine thsc_createLaserRays3DRec (laserBeam, blockCount, blockList, timeStep, timeSimulation)

  implicit none

  integer, intent (in) :: laserBeam
  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeStep
  real,    intent (in) :: timeSimulation

  return
end subroutine thsc_createLaserRays3DRec
