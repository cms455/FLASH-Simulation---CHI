!!****if* source/diagnostics/XrayImaging/localAPI/xray_adjustRadialXY
!!
!! NAME
!!
!!  xray_adjustRadialXY
!!
!! SYNOPSIS
!!
!!  call xray_adjustRadialXY (real (inout)        :: x,y,
!!                            real (in)           :: dx,dy,
!!                            real (in)           :: r,
!!                            real (in), optional :: rold)
!!
!! DESCRIPTION
!!
!!  This routine adjusts the 3D X-ray's out-of-sync radial components (x,y) to match the supplied
!!  radial value 'r'. If the old radius 'rold' is supplied, it is assumed that this value
!!  matches the supplied radial components, i.e. that rold = sqrt (x^2 + y^2). If the old radius
!!  is zero, i.e. if either (x,y) = (0,0) or rold = 0, then the X-ray's direction vector components
!!  (dx,dy) are used. If also (dx,dy) = (0,0), as is the case for X-rays travelling parallel to
!!  the z-axis, the routine does nothing and leaves (x,y) unadjusted.
!!
!! ARGUMENTS
!!
!!  x    : x-coordinate of 3D X-ray
!!  y    : y-coordinate of 3D X-ray
!!  dx   : x-coordinate of the 3D X-ray direction vector
!!  dy   : y-coordinate of the 3D X-ray direction vector
!!  r    : radial value of the 3D X-ray
!!  rold : old radial value of the 3D X-ray
!!
!! NOTES
!!
!!***

subroutine xray_adjustRadialXY (x,y,dx,dy,r,rold)

  implicit none

  real, intent (inout)        :: x,y
  real, intent (in)           :: dx,dy
  real, intent (in)           :: r
  real, intent (in), optional :: rold

  x = 0.0
  y = 0.0

  return
end subroutine xray_adjustRadialXY
