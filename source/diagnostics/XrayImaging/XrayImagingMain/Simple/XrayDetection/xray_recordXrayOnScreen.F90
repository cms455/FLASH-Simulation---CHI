!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayDetection/xray_recordXrayOnScreen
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

  use XrayImaging_data,  ONLY : xray_detectors,       &
                                xray_maxAttenuation,  &
                                xray_screenXrayCount, &
                                xray_screenXrays

  use Driver_interface,  ONLY : Driver_abortFlash

  implicit none

#include "constants.h"
#include "Flash.h"
#include "XrayImaging.h"

  real,    intent (in) :: pixelI, pixelJ
  real,    intent (in) :: attenuation
  integer, intent (in) :: detector

  real :: intensity
  real :: pixelWidth
  real :: xScreen, yScreen
!
!
!     ...Load the detector specifics.
!
!
  pixelWidth = xray_detectors (detector) % pixelWidth    ! in units of sidelength

  xScreen = (pixelI - 0.5) * pixelWidth    ! rescaled to [0-1]
  yScreen = (pixelJ - 0.5) * pixelWidth    ! rescaled to [0-1]

  if (attenuation >= xray_maxAttenuation) then
      intensity = 0.0
  else
      intensity = exp (-attenuation)
  end if

  xray_screenXrayCount = xray_screenXrayCount + 1

  xray_screenXrays (SCREEN_POSX, xray_screenXrayCount) = xScreen
  xray_screenXrays (SCREEN_POSY, xray_screenXrayCount) = yScreen
  xray_screenXrays (SCREEN_INTY, xray_screenXrayCount) = intensity
  xray_screenXrays (SCREEN_DETC, xray_screenXrayCount) = real (detector)
!
!
!     ...Ready!
!
!
  return
end subroutine xray_recordXrayOnScreen
