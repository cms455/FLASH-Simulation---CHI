!!****if* source/diagnostics/XrayImaging/localAPI/xray_traceBlockXrays2DCyl3D
!!
!! NAME
!!
!!  xray_traceBlockXrays2DCyl3D
!!
!! SYNOPSIS
!!
!!  call xray_traceBlockXrays2DCyl3D (integer (in) :: xrayFirst
!!                                    integer (in) :: xrayLast,
!!                                    integer (in) :: iminBlock,
!!                                    integer (in) :: imaxBlock,
!!                                    integer (in) :: jminBlock,
!!                                    integer (in) :: jmaxBlock,
!!                                    real    (in) :: rminBlock,
!!                                    real    (in) :: rmaxBlock,
!!                                    real    (in) :: zminBlock,
!!                                    real    (in) :: zmaxBlock,
!!                                    real    (in) :: deltaInvR,
!!                                    real    (in) :: deltaInvZ)
!!
!! DESCRIPTION
!!
!!  Traces the movement of the current collection of X-rays through one 2D cylindrical
!!  block for 3D X-ray tracing in 2D cylindrical domains. On exit, each X-ray has either:
!!
!!            i)  reached a different (yet unknown) block
!!           ii)  has reached the domain boundary and exited
!!
!! ARGUMENTS
!!
!!  xrayFirst : first X-ray index to be considered
!!  xrayLast  : last X-ray index to be considered
!!  iminBlock : minimum cell i-index limit defining the interior block
!!  imaxBlock : maximum cell i-index limit defining the interior block
!!  jminBlock : minimum cell j-index limit defining the interior block
!!  jmaxBlock : maximum cell j-index limit defining the interior block
!!  rminBlock : minimum radial coordinate limit of the block
!!  rmaxBlock : maximum radial coordinate limit of the block
!!  zminBlock : minimum  axial coordinate limit of the block
!!  zmaxBlock : maximum  axial coordinate limit of the block
!!  deltaInvR : inverse of the cell's radial dimension
!!  deltaInvZ : inverse of the cell's  axial dimension
!!
!! NOTES
!!        
!!  The code allows for threading to be used on the outer X-ray trace loop.
!!  The paths of the X-rays are straight lines through each 2D cylindrical
!!  (torus) cell.
!!
!!***

subroutine xray_traceBlockXrays2DCyl3D (xrayFirst, xrayLast,  &
                                        iminBlock, imaxBlock, &
                                        jminBlock, jmaxBlock, &
                                        rminBlock, rmaxBlock, &
                                        zminBlock, zmaxBlock, &
                                        deltaInvR, deltaInvZ  ) 

  implicit none

  integer, intent (in) :: xrayFirst, xrayLast
  integer, intent (in) :: iminBlock, imaxBlock
  integer, intent (in) :: jminBlock, jmaxBlock
  real,    intent (in) :: rminBlock, rmaxBlock
  real,    intent (in) :: zminBlock, zmaxBlock
  real,    intent (in) :: deltaInvR, deltaInvZ

  return
end subroutine xray_traceBlockXrays2DCyl3D
