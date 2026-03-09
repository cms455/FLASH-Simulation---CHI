!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_setupXrays
!!
!! NAME
!!
!!  xray_setupXrays
!!
!! SYNOPSIS
!!
!!  call xray_setupXrays ()
!!
!! DESCRIPTION
!!
!!  Sets up the X-rays, which means to allocate the needed X-ray array and the corresponding
!!  X-ray attenuation array. The X-ray array is used to track the X-rays through the domain,
!!  while the separate X-ray attenuation array will collect the total sum of the exponent
!!  part of the attenuation for each X-ray.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine xray_setupXrays ()

  implicit none

  return
end subroutine xray_setupXrays
