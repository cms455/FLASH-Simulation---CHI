!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_createDetectorRays
!!
!! NAME
!!
!!  thsc_createDetectorRays
!!
!! SYNOPSIS
!!
!!  call thsc_createDetectorRays (integer, intent (in) :: detector, 
!!                                integer, intent (in) :: blockCount, 
!!                                integer, intent (in) :: blockList (:))
!!
!! DESCRIPTION
!!
!!  Generates Thomson scattering detector rays for the detector and places them in their initial blocks.
!!  This routine calls the appropriate subroutines according to the domain grid geometry specified.
!!
!! ARGUMENTS
!!
!!  detector       : the detector ID
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!
!!***

subroutine thsc_createDetectorRays (detector, blockCount, blockList)

  implicit none

  integer, intent (in) :: detector
  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)

  return
end subroutine thsc_createDetectorRays
