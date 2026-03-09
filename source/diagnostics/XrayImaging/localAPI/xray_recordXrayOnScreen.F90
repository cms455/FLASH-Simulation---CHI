!!****if* source/diagnostics/XrayImaging/localAPI/xray_recordXrayOnScreen
!!
!! NAME
!!
!!  xray_recordXrayOnScreen
!!
!! SYNOPSIS
!!
!!  call xray_recordXrayOnScreen (real    (in) :: pixelI,
!!                                real    (in) :: pixelJ,
!!                                real    (in) :: attenuation,
!!                                integer (in) :: detector)
!!
!! DESCRIPTION
!!
!!  Records the X-ray as a screen X-ray on the specified detector screen. The X-ray
!!  is characterized by its screen integer pixel pair (i,j), its attenuation value and
!!  its detector screen. The pixel pair (i,j) is translated into the screen X-ray's local
!!  screen coordinate pair (x,y) and the attenuation is used to calculate the screen
!!  X-ray's intensity.
!!
!! ARGUMENTS
!!
!!  pixelI      : the integer pixel i coordinate of the X-ray (as real)
!!  pixelI      : the integer pixel j coordinate of the X-ray (as real)
!!  attenuation : the attenuation value of the X-ray
!!  detector    : the X-ray's detector screen number
!!
!! NOTES
!!
!!***

subroutine xray_recordXrayOnScreen (pixelI, pixelJ, attenuation, detector)

  implicit none

  real,    intent (in) :: pixelI, pixelJ
  real,    intent (in) :: attenuation
  integer, intent (in) :: detector

  return
end subroutine xray_recordXrayOnScreen
