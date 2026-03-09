!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_traceXrays2DCyl3D
!!
!! NAME
!!
!!  xray_traceXrays2DCyl3D
!!
!! SYNOPSIS
!!
!!  call xray_traceXrays2DCyl3D (integer, intent (in) :: blockCount, 
!!                               integer, intent (in) :: blockList (:))
!!
!! DESCRIPTION
!!
!!  Processes all 3D X-rays through all 2D cylindrical blocks on the current processor.
!!  On exit, each X-ray has accumulated the collective attenuation exponent sum corresponding
!!  to the current processor.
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

subroutine xray_traceXrays2DCyl3D (blockCount, blockList)

  implicit none

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)

  return
end subroutine xray_traceXrays2DCyl3D
