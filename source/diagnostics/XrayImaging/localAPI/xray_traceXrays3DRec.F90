!!****if* source/diagnostics/XrayImaging/localAPI/xray_traceXrays3DRec
!!
!! NAME
!!
!!  xray_traceXrays3DRec
!!
!! SYNOPSIS
!!
!!  call xray_traceXrays3DRec ()
!!
!! DESCRIPTION
!!
!!  Processes all X-rays on the collection of blocks on the current processor for
!!  those geometries consisting formally of 3D rectangular grids (cartesian).
!!  On exit, each X-ray has either:
!!
!!            i)  reached a different (yet unknown) block
!!           ii)  has reached the domain boundary and exited
!!
!!  Each X-ray will have accumulated the collective attenuation exponent sum
!!  corresponding to the current processor.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!  The use of threading is possible for tracing the X-rays through each block. 
!!
!!***

subroutine xray_traceXrays3DRec ()

  implicit none

  return
end subroutine xray_traceXrays3DRec
