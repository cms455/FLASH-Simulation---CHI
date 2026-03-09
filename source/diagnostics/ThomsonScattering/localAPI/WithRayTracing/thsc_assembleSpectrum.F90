!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_assembleSpectrum
!!
!! NAME
!!
!!  thsc_assembleSpectrum
!!
!! SYNOPSIS
!!
!!  call thsc_assembleSpectrum (integer, intent (in) :: laserBeam, 
!!                              integer, intent (in) :: detector, 
!!                              integer, intent (in) :: blockCount, 
!!                              integer, intent (in) :: blockList (:), 
!!                              real,    intent (in) :: timeStep,
!!                              real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Assembles the Thomson scattering spectrum for an active specific laser/detector pair. Allocates
!!  interaction region (IR) laser (I) and detector (S) spectrum data by relaunching the batches of
!!  laser beam (I, for incident) rays and corresponding detector screen (S, for scattered) rays for
!!  the specified laser beam onto the domain and transports them through the domain, this time
!!  depositing the laser ray energies. After the relaunch is over, the local I and S spectrum data
!!  for the current processor sits in the corresponding arrays and is combined to determine the
!!  contribution to the overall Thomson spectrum for the current laser/detector pair.
!!
!!  The code consists of the following basic steps:
!!
!!         1) Allocate the interaction region cell data arrays
!!         2) Recreate the complete set of I and S rays on the domain surface
!!            (both, if memory permits, separate otherwise)
!!         3) Follow the rays motion through the domain with I rays depositing energy in the domain
!!         4) Record the interaction region cell data
!!         5) Assemble spectrum contribution from the interaction region cell data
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
!!  of generated rays.
!!
!!***

subroutine thsc_assembleSpectrum (laserBeam, detector, blockCount, blockList, timeStep, timeSimulation)

  implicit none

  integer, intent (in) :: laserBeam
  integer, intent (in) :: detector
  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeStep
  real,    intent (in) :: timeSimulation

  return
end subroutine thsc_assembleSpectrum
