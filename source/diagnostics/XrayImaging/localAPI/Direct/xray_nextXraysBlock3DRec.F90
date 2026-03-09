!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_nextXraysBlock3DRec
!!
!! NAME
!!
!!  xray_nextXraysBlock3DRec
!!
!! SYNOPSIS
!!
!!  call xray_nextXraysBlock3DRec (integer, intent (in) :: blockCount)
!!
!! DESCRIPTION
!!
!!  Loops over all X-rays and all blocks on the current processor and finds
!!  the next block number that each X-ray enters. If no such block is found,
!!  the block number entry of the X-ray is marked as zero. This routine is for
!!  those geometries consisting formally of 3D rectangular grids (cartesian).
!!
!! ARGUMENTS
!!
!!  blockCount : Number of blocks on current processor
!!
!! NOTES
!!
!!  The code allows for threading to be used on the outer X-ray trace loop.
!!
!!***

subroutine xray_nextXraysBlock3DRec (blockCount)

  implicit none

  integer, intent (in)  :: blockCount

  return
end subroutine xray_nextXraysBlock3DRec
