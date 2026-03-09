!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_nextXraysBlock2DCyl3D
!!
!! NAME
!!
!!  xray_nextXraysBlock2DCyl3D
!!
!! SYNOPSIS
!!
!!  call xray_nextXraysBlock2DCyl3D (integer, intent (in) :: blockCount)
!!
!! DESCRIPTION
!!
!!  Loops over all X-rays and all blocks on the current processor and finds
!!  the next block number that each X-ray enters. If no such block is found,
!!  the block number entry of the X-ray is marked as zero. This routine is for
!!  3D X-ray tracing in 2D cylindrical domains.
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

subroutine xray_nextXraysBlock2DCyl3D (blockCount)

  implicit none

  integer, intent (in)  :: blockCount

  return
end subroutine xray_nextXraysBlock2DCyl3D
