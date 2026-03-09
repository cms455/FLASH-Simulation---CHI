!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_countIRcells
!!
!! NAME
!!
!!  thsc_thsc_countIRcells
!!
!! SYNOPSIS
!!
!!  call thsc_thsc_countIRcells (integer, intent (in) :: blockCount,
!!                               integer, intent (in) :: blockList (:))
!!
!! DESCRIPTION
!!
!!  Identifies and counts interaction region (IR) cells for all blocks on the current processor.
!!  This routine calls the appropriate subroutines according to the domain grid geometry specified.
!!
!! ARGUMENTS
!!
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!
!!***

subroutine thsc_countIRcells (blockCount, blockList)

  implicit none

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)

  return
end subroutine thsc_countIRcells
