!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_findInteractionRegion
!!
!! NAME
!!
!!  thsc_findInteractionRegion
!!
!! SYNOPSIS
!!
!!  call thsc_findInteractionRegion (integer, intent (in) :: laserBeam, 
!!                                   integer, intent (in) :: detector, 
!!                                   integer, intent (in) :: blockCount, 
!!                                   integer, intent (in) :: blockList (:), 
!!                                   real,    intent (in) :: timeStep,
!!                                   real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Determines the Thomson scattering interaction region for an active specific laser/detector pair, identified
!!  by their corresponding ID's. Launches batches of laser beam (I, for incident) rays and corresponding detector
!!  screen (S, for scattered) rays for a specific laser beam onto the domain and transports them through the
!!  domain without domain update. The Thomson scattering interaction region is defined as those cells in the
!!  domain, which will be hit by both I and S rays. Both type of rays are allowed to refract inside the domain.
!!  The I rays will not change the domain (increase temperature), i.e. the I rays will not deposit energy as
!!  they traverse the domain. The same frequency of the S rays is used as the I ray frequency, although in a
!!  true Thomson scattering experiment the S rays will have a spread of frequencies due to the velocity of the
!!  electrons.
!!
!!  The code consists of the following basic steps:
!!
!!         1) Create the complete set of I and S rays on the domain surface
!!            (both, if memory permits, separate otherwise)
!!         2) Follow the rays motion through the domain
!!         3) Record how many I and S rays hit each cell
!!
!! ARGUMENTS
!!
!!  laserBeam      : the laser beam ID
!!  detector       : the detector ID
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!  timeStep       : The current time step duration
!!  timeSimulation : current simulation time
!!
!! NOTES
!!          
!!  The current implementation computes the rays path using geometric optics assumptions. The memory
!!  supplied for the rays has to be such it can at least accomodate a complete set of one type (I or S)
!!  of generated rays. This memory requirement is checked at initialization level.
!!
!!***

subroutine thsc_findInteractionRegion (laserBeam, detector, blockCount, blockList, timeStep, timeSimulation)

  implicit none

  integer, intent (in) :: laserBeam
  integer, intent (in) :: detector
  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeStep
  real,    intent (in) :: timeSimulation

  return
end subroutine thsc_findInteractionRegion
