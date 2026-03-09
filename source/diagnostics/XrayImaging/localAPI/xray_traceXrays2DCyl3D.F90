!!****if* source/diagnostics/XrayImaging/localAPI/xray_traceXrays2DCyl3D
!!
!! NAME
!!
!!  xray_traceXrays2DCyl3D
!!
!! SYNOPSIS
!!
!!  call xray_traceXrays2DCyl3D ()
!!
!! DESCRIPTION
!!
!!  Processes all 3D X-rays through all 2D cylindrical blocks on the current processor.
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

subroutine xray_traceXrays2DCyl3D ()

  implicit none

  return
end subroutine xray_traceXrays2DCyl3D
