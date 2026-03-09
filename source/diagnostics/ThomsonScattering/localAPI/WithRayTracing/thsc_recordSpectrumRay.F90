!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_recordSpectrumRay
!!
!! NAME
!!
!!  thsc_recordSpectrumRay
!!
!! SYNOPSIS
!!
!!  call thsc_recordSpectrumRay (integer, intent (in) :: tagIR, 
!!                               integer, intent (in) :: rayType, 
!!                               real,    intent (in) :: rayPower,
!!                               real,    intent (in) :: velX,
!!                               real,    intent (in) :: velY,
!!                               real,    intent (in) :: velZ,
!!                               real,    intent (in) :: length)
!!
!! DESCRIPTION
!!
!!  The current information about the ray of rayType = 1 (laser,I) or 2 (detector,S) is added to
!!  the corresponding interaction region (IR) cell data arrays. When exiting this routine the
!!  corresponding IR cell counter has been increased by +1.
!!
!! ARGUMENTS
!!
!!  tagIR       : the IR cell tag
!!  rayType     : the type of ray (1 = laser,I or 2 = detector,S)
!!  rayPower    : the ray power (true power for laser rays, relative power for detector rays)
!!  velX        : x-component of velocity (direction)
!!  velY        : y-component of velocity (direction)
!!  velZ        : z-component of velocity (direction)
!!  length      : ray distance travelled in IR cell (significant for laser rays only)
!!
!! NOTES
!!          
!!***

subroutine thsc_recordSpectrumRay (tagIR, rayType, rayPower, velX, velY, velZ, length)

  implicit none

  integer, intent (in) :: tagIR
  integer, intent (in) :: rayType
  real,    intent (in) :: rayPower
  real,    intent (in) :: velX
  real,    intent (in) :: velY
  real,    intent (in) :: velZ
  real,    intent (in) :: length

  return
end subroutine thsc_recordSpectrumRay
