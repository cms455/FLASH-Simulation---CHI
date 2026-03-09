!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_createDetectorRays3DRec
!!
!! NAME
!!
!!  thsc_createDetectorRays3DRec
!!
!! SYNOPSIS
!!
!!  call thsc_createDetectorRays3DRec (integer, intent (in) :: detector, 
!!                                     integer, intent (in) :: blockCount,
!!                                     integer, intent (in) :: blockList (:))
!!
!! DESCRIPTION
!!
!!  Generates Thomson scattering detector rays for the detector and places them in their initial blocks
!!  for those geometries consisting formally of 3D rectangular grids (cartesian). On exit, detector rays
!!  hitting the domain boundary have been generated for the current processor. Their block IDs are not
!!  ordered because the rays are generated statistically inside the beam.
!!
!! ARGUMENTS
!!
!!  detector   : the detector ID
!!  blockCount : Number of blocks on current processor
!!  blockList  : All block ID numbers
!!
!! NOTES
!!
!!  The detector rays will have the same frequency and initial speed than the corresponding 
!!  ones of the associated laser beam.
!!
!!***

subroutine thsc_createDetectorRays3DRec (detector, blockCount, blockList)

  implicit none

  integer, intent (in) :: detector
  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)

  return
end subroutine thsc_createDetectorRays3DRec
