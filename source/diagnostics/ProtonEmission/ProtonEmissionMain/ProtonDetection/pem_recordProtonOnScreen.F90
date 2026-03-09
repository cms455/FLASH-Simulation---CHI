!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonDetection/pem_recordProtonOnScreen
!!
!! NAME
!!
!!  pem_recordProtonOnScreen
!!
!! SYNOPSIS
!!
!!  call pem_recordProtonOnScreen (real (in) :: px,
!!                                 real (in) :: py,
!!                                 real (in) :: pz,
!!                                 real (in) :: vx,
!!                                 real (in) :: vy,
!!                                 real (in) :: vz)
!!
!! DESCRIPTION
!!
!!  Records the proton on the nearest emission detector screen. The proton has an initial
!!  position and direction (velocity). The routine records the (x,y) location on
!!  the screen in terms of local screen coordinates. The (x,y) screen coordinates are
!!  rescaled to the square screen side length, such that all protons within the screen
!!  have screen coordinate paris (x,y) within the range [0,1]. Protons not hitting any
!!  screen or not passing through their corresponding pinholes (if present) are discarded.
!!
!!  Procedure:
!!
!!                                    |\                     C = detector center
!!                                    | \
!!                                    |  \                   H = pinhole center
!!                                    |   \
!!                                    | uY|\                 n = normal unit vector
!!                                    |   | \
!!                                    |   |  \         uX,uY,n = form a right hand rule
!!               / \         detector |   |   |                  orthogonal vector system:
!!              | H-|---------------- |---C---|---> n                n = uY x uX
!!               \ /          screen  \  / \  |
!!            circular                 \/   \ |              P = position of proton
!!             pinhole                 /\  uX\|
!!                                    /  \    |              v = velocity vector of proton
!!                                   /    \   |
!!                                  /      \  |          (x,y) = local screen coordinates
!!                                 /        \ |                  (basis = uX,uY) where proton
!!                                /          \|                   will hit the screen plane
!!                               /
!!                              /
!!                             /
!!                            P---> v -----------(x,y)
!!
!!
!!  From geometry:
!!
!!                    i) s = [(C - P) dot n] / [v dot n] > 0  ->  proton hits screen plane
!!
!!                   ii) x = uY dot [v cross (C - P)] / [v dot n]
!!
!!                  iii) y = uX dot [(C - P) cross v] / [v dot n]
!!
!!                   iv) if [v dot n] = 0  ->  parallel to screen plane, no hit
!!
!!                    v) sv -> vector between P and screen hitting position
!!
!!                   vi) min (s > 0) -> indicates nearest detector screen
!!
!!
!!  If a pinhole was attached (non-zero pinhole radius) to the detector screen, the same
!!  equations can be used to check if the proton goes through the pinhole. The current
!!  definition of the pinhole implies that its center H is located opposite to the normal
!!  unit vector n and its circular opening is co-planar with the plane of the detector
!!  screen. Hence the unit vector pair (uX,uY) from the detector screen can be used to
!!  characterize the pinhole circular plane as well. The local pinhole circular plane
!!  coordinates (x,y) where the proton will hit the pinhole plane, are calculated in the
!!  same way as for the detector screen, using equations ii) and iii), but with C replaced
!!  by H:
!!  
!!                   ii) x = uY dot [v cross (H - P)] / [v dot n]
!!
!!                  iii) y = uX dot [(H - P) cross v] / [v dot n]
!!
!!  From these values the square of the distance x^2 + y^2 is formed and checked against
!!  the square of the given pinhole radius, to see if the proton made it through the hole.
!!
!!
!! ARGUMENTS
!!
!!  px       : position global x-coordinate of the proton
!!  py       : position global y-coordinate of the proton
!!  pz       : position global z-coordinate of the proton
!!  vx       : velocity x-coordinate component of the proton
!!  vy       : velocity y-coordinate component of the proton
!!  vz       : velocity z-coordinate component of the proton
!!
!! NOTES
!!
!!***

subroutine pem_recordProtonOnScreen (px, py, pz, vx, vy, vz)

  use ProtonEmission_data,  ONLY : pem_detectors,           &
                                   pem_largestPositiveReal, &
                                   pem_numberOfDetectors,   &
                                   pem_screenProtonCount,   &
                                   pem_screenProtons

  use Driver_interface,     ONLY : Driver_abortFlash

  implicit none

#include "constants.h"
#include "Flash.h"
#include "ProtonEmission.h"

  real, intent (in) :: px, py, pz
  real, intent (in) :: vx, vy, vz

  logical :: onScreen
  logical :: recordProton

  integer :: detector, detectorRecord

  real    :: cpvx, cpvy, cpvz
  real    :: cpx, cpy, cpz
  real    :: hpvx, hpvy, hpvz
  real    :: hpx, hpy, hpz
  real    :: nx, ny, nz
  real    :: pinholeRadius
  real    :: s, sRecord
  real    :: sHalf, sInv
  real    :: uXx, uXy, uXz
  real    :: uYx, uYy, uYz
  real    :: vdotn, vdotnInv, vdotnInvRecord
  real    :: x, y, xRecord, yRecord
!
!
!     ...Loop over all detectors.
!
!
  sRecord = pem_largestPositiveReal
  recordProton = .false.

  do detector = 1, pem_numberOfDetectors

     nx  = pem_detectors (detector) % normalX
     ny  = pem_detectors (detector) % normalY
     nz  = pem_detectors (detector) % normalZ

     cpx = pem_detectors (detector) % centerX  -  px
     cpy = pem_detectors (detector) % centerY  -  py
     cpz = pem_detectors (detector) % centerZ  -  pz

     uXx = pem_detectors (detector) % axisXunitX
     uXy = pem_detectors (detector) % axisXunitY
     uXz = pem_detectors (detector) % axisXunitZ

     uYx = pem_detectors (detector) % axisYunitX
     uYy = pem_detectors (detector) % axisYunitY
     uYz = pem_detectors (detector) % axisYunitZ

     sHalf = pem_detectors (detector) % sideLengthHalf
     sInv  = pem_detectors (detector) % sideLengthInv
!
!
!     ...Form the scalar product of v with n and check, if the proton travels parallel to
!        the screen (a miss). If not, calculate its inverse.
!
!
     vdotn = vx * nx + vy * ny + vz * nz
     if (vdotn == 0.0) cycle                          ! take next detector
     vdotnInv = 1.0 / vdotn
!
!
!     ...Form the scalar product of (C-P) with n and check, if the proton travels away from
!        the screen (a miss).
!
!
     s = (cpx * nx + cpy * ny + cpz * nz) * vdotnInv
     if (s <= 0.0) cycle                              ! take next detector
!
!
!     ...We are now sure the proton hits the screen plane. Form the cross product of (c-p)
!        with v and calculate the (x,y) screen coordinates from the center of the screen.
!        Then shift to positive (x,y) pairs within the screen and rescale to [0-1]. Determine,
!        if the proton hits the current detector screen. If it does, check, if its 's'
!        value is smaller than the current minimum. If yes, save the (x,y) pair and detector
!        ID.
!
!
     cpvx = cpy * vz - cpz * vy
     cpvy = cpz * vx - cpx * vz
     cpvz = cpx * vy - cpy * vx

     x = - vdotnInv * (uYx * cpvx + uYy * cpvy + uYz * cpvz)
     y =   vdotnInv * (uXx * cpvx + uXy * cpvy + uXz * cpvz)
     x = (x + sHalf) * sInv
     y = (y + sHalf) * sInv

     onScreen = (x >= 0.0 .and. x <= 1.0 .and. y >= 0.0 .and. y <= 1.0)

     if (onScreen .and. s < sRecord) then
         recordProton = .true.
         sRecord = s
         xRecord = x
         yRecord = y
         vdotnInvRecord = vdotnInv
         detectorRecord = detector
     end if

  end do
!
!
!     ...Record the proton (if at all) on the nearest detector. Do so only if it
!        goes through the detectors associated pinhole (if present).
!
!
  if (recordProton) then

      pinholeRadius = pem_detectors (detectorRecord) % pinholeRadius

      if (pinholeRadius > 0.0) then

          hpx = pem_detectors (detectorRecord) % pinholeX - px
          hpy = pem_detectors (detectorRecord) % pinholeY - py
          hpz = pem_detectors (detectorRecord) % pinholeZ - pz

          uXx = pem_detectors (detectorRecord) % axisXunitX
          uXy = pem_detectors (detectorRecord) % axisXunitY
          uXz = pem_detectors (detectorRecord) % axisXunitZ

          uYx = pem_detectors (detectorRecord) % axisYunitX
          uYy = pem_detectors (detectorRecord) % axisYunitY
          uYz = pem_detectors (detectorRecord) % axisYunitZ

          hpvx = hpy * vz - hpz * vy
          hpvy = hpz * vx - hpx * vz
          hpvz = hpx * vy - hpy * vx

          x = - vdotnInvRecord * (uYx * hpvx + uYy * hpvy + uYz * hpvz)
          y =   vdotnInvRecord * (uXx * hpvx + uXy * hpvy + uXz * hpvz)

          recordProton = (x*x + y*y <= pinholeRadius * pinholeRadius)
      end if

      if (recordProton) then
          pem_screenProtonCount = pem_screenProtonCount + 1
          pem_screenProtons (EMSCREEN_POSX, pem_screenProtonCount) = xRecord
          pem_screenProtons (EMSCREEN_POSY, pem_screenProtonCount) = yRecord
          pem_screenProtons (EMSCREEN_DETC, pem_screenProtonCount) = real (detectorRecord)
      end if

  end if
!
!
!     ...Ready!
!
!
  return
end subroutine pem_recordProtonOnScreen
