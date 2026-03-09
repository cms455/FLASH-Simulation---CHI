!!****if* source/diagnostics/XrayImaging/localAPI/xray_traceBlockXrays3DRec
!!
!! NAME
!!
!!  xray_traceBlockXrays3DRec
!!
!! SYNOPSIS
!!
!!  call xray_traceBlockXrays3DRec (integer (in) :: xrayFirst
!!                                  integer (in) :: xrayLast,
!!                                  integer (in) :: iminBlock,
!!                                  integer (in) :: imaxBlock,
!!                                  integer (in) :: jminBlock,
!!                                  integer (in) :: jmaxBlock,
!!                                  integer (in) :: kminBlock,
!!                                  integer (in) :: kmaxBlock,
!!                                  real    (in) :: xminBlock,
!!                                  real    (in) :: xmaxBlock,
!!                                  real    (in) :: yminBlock,
!!                                  real    (in) :: ymaxBlock,
!!                                  real    (in) :: zminBlock,
!!                                  real    (in) :: zmaxBlock,
!!                                  real    (in) :: deltaInvX,
!!                                  real    (in) :: deltaInvY,
!!                                  real    (in) :: deltaInvZ)
!!
!! DESCRIPTION
!!
!!  Traces the movement of the current collection of X-rays through one block
!!  for those geometries consisting formally of 3D rectangular grids (cartesian).
!!  On exit, each X-ray has either:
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
!!  kminBlock : minimum cell k-index limit defining the interior block
!!  kmaxBlock : maximum cell k-index limit defining the interior block
!!  xminBlock : minimum x-coordinate limit of the block
!!  xmaxBlock : maximum x-coordinate limit of the block
!!  yminBlock : minimum y-coordinate limit of the block
!!  ymaxBlock : maximum y-coordinate limit of the block
!!  zminBlock : minimum z-coordinate limit of the block
!!  zmaxBlock : maximum z-coordinate limit of the block
!!  deltaInvX : inverse of the cell's x-dimension
!!  deltaInvY : inverse of the cell's y-dimension
!!  deltaInvZ : inverse of the cell's z-dimension
!!
!! NOTES
!!        
!!  The code allows for threading to be used on the outer X-ray trace loop.
!!  The paths of the X-rays are straight lines through each cell. 
!!
!!***

subroutine xray_traceBlockXrays3DRec (xrayFirst, xrayLast,           &
                                      iminBlock, imaxBlock,          &
                                      jminBlock, jmaxBlock,          &
                                      kminBlock, kmaxBlock,          &
                                      xminBlock, xmaxBlock,          &
                                      yminBlock, ymaxBlock,          &
                                      zminBlock, zmaxBlock,          &
                                      deltaInvX, deltaInvY, deltaInvZ) 

  implicit none

  integer, intent (in) :: xrayFirst, xrayLast
  integer, intent (in) :: iminBlock, imaxBlock
  integer, intent (in) :: jminBlock, jmaxBlock
  integer, intent (in) :: kminBlock, kmaxBlock
  real,    intent (in) :: xminBlock, xmaxBlock
  real,    intent (in) :: yminBlock, ymaxBlock
  real,    intent (in) :: zminBlock, zmaxBlock
  real,    intent (in) :: deltaInvX, deltaInvY, deltaInvZ

  return
end subroutine xray_traceBlockXrays3DRec
