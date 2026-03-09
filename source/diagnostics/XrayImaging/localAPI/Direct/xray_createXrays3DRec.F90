!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_createXrays3DRec
!!
!! NAME
!!
!!  xray_createXrays3DRec
!!
!! SYNOPSIS
!!
!!  call xray_createXrays3DRec (real, intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Generates maximum number of X-rays that can be hold in memory on the current processor for
!!  3D rectangular grids (cartesian). All processors generate the same X-rays, each processor
!!  then tracing them through their sets of blocks. On exit of this routine, all X-rays will
!!  have the necessary data for the block tracing to take place. The X-ray attenuation array
!!  will also be initialized here.
!!
!! ARGUMENTS
!!
!!  timeSimulation : current simulation time
!!
!! NOTES
!!
!!***

subroutine xray_createXrays3DRec (timeSimulation)

  implicit none

  return
end subroutine xray_createXrays3DRec
