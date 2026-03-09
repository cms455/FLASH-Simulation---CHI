!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Spectrum/thsc_recordSpectrumRay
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

  use ThomsonScattering_data, ONLY : thsc_cellIRrayCountI,    &
                                     thsc_cellIRrayCountS,    &
                                     thsc_cellIRrayI,         &
                                     thsc_cellIRrayS,         &
                                     thsc_localIRcellCount,   &
                                     thsc_maxIRcellIrayCount, &
                                     thsc_maxIRcellSrayCount, &
                                     thsc_speedOfLightInv

  use Logfile_interface,      ONLY : Logfile_stamp

  use Driver_interface,       ONLY : Driver_abortFlash

  implicit none

#include "constants.h"
#include "Flash.h"
#include "ThomsonScattering.h"

  integer, intent (in) :: tagIR
  integer, intent (in) :: rayType
  real,    intent (in) :: rayPower
  real,    intent (in) :: velX
  real,    intent (in) :: velY
  real,    intent (in) :: velZ
  real,    intent (in) :: length

  integer :: nI, nS

  real    :: beta
  real    :: kx, ky, kz
  real    :: speed, speedInv
!
!
!     ...Add the IR ray data.
!
!
  if (tagIR > thsc_localIRcellCount) then
      call Driver_abortFlash ("thsc_recordSpectrumRay: Too many IR cells!")
  end if
!
!
!     ...Form direction unit vector from given velocity components.
!
!
  speed = sqrt (velX * velX + velY * velY + velZ * velZ)
  speedInv = 1.0 / speed

  kx = velX * speedInv
  ky = velY * speedInv
  kz = velZ * speedInv

  beta = speed * thsc_speedOfLightInv 
!
!
!     ...Add the laser ray info.
!
!
  if (rayType == 1) then

      nI = thsc_cellIRrayCountI (tagIR)
      nI = nI + 1

      if (nI > thsc_maxIRcellIrayCount) then
          call Driver_abortFlash ("thsc_recordSpectrumRay: Too many laser rays for an IR cell!")
      end if

      thsc_cellIRrayI (IR_DIRX, nI, tagIR) = kx
      thsc_cellIRrayI (IR_DIRY, nI, tagIR) = ky
      thsc_cellIRrayI (IR_DIRZ, nI, tagIR) = kz
      thsc_cellIRrayI (IR_POWR, nI, tagIR) = rayPower
      thsc_cellIRrayI (IR_DIST, nI, tagIR) = length

      thsc_cellIRrayCountI (tagIR) = nI
!
!
!     ...Add the detector ray info.
!
!
  else if (rayType == 2) then

      nS = thsc_cellIRrayCountS (tagIR)
      nS = nS + 1

      if (nS > thsc_maxIRcellSrayCount) then
          call Driver_abortFlash ("thsc_recordSpectrumRay: Too many detector rays for an IR cell!")
      end if

      thsc_cellIRrayS (IR_DIRX, nS, tagIR) = - kx      !
      thsc_cellIRrayS (IR_DIRY, nS, tagIR) = - ky      ! -ve because leaving the cell
      thsc_cellIRrayS (IR_DIRZ, nS, tagIR) = - kz      !
      thsc_cellIRrayS (IR_POWR, nS, tagIR) = rayPower

      thsc_cellIRrayCountS (tagIR) = nS

  else
      call Driver_abortFlash ("thsc_recordSpectrumRay: Unknown ray type for an IR cell!")
  end if
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_recordSpectrumRay
