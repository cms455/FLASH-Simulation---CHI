!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_countIRcells3DRec
!!
!! NAME
!!
!!  thsc_countIRcells3DRec
!!
!! SYNOPSIS
!!
!!  call thsc_countIRcells3DRec (integer, intent (in) :: blockCount,
!!                               integer, intent (in) :: blockList (:))
!!
!! DESCRIPTION
!!
!!  Loop over all blocks on current processor and over all cells in these blocks for those geometries
!!  consisting formally of 3D rectangular grids (cartesian). Identify those cells which have both a
!!  laser beam ray (I) and a detector ray (S) count > 0. These cells belong to the interaction region
!!  (IR) and need to be tagged. Overall maximum counts for I and S rays need to be established.
!!
!! ARGUMENTS
!!
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!
!! NOTES
!!
!!***

subroutine thsc_countIRcells3DRec (blockCount, blockList)

  implicit none

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)

  return
end subroutine thsc_countIRcells3DRec
