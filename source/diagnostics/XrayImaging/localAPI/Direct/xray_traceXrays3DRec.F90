!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_traceXrays3DRec
!!
!! NAME
!!
!!  xray_traceXrays3DRec
!!
!! SYNOPSIS
!!
!!  call xray_traceXrays3DRec (integer, intent (in) :: blockCount, 
!!                             integer, intent (in) :: blockList (:))
!!
!! DESCRIPTION
!!
!!  Processes all X-rays through all blocks on the current processor for
!!  those geometries consisting formally of 3D rectangular grids (cartesian).
!!  On exit, each X-ray has accumulated the collective attenuation exponent
!!  sum corresponding to the current processor.
!!
!! ARGUMENTS
!!
!!  blockCount : Number of blocks on current processor
!!  blockList  : All block ID numbers
!!
!! NOTES
!!
!!  The use of threading is possible for tracing the X-rays through each block. 
!!
!!***

subroutine xray_traceXrays3DRec (blockCount, blockList)

  implicit none

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)

  return
end subroutine xray_traceXrays3DRec
