!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonDetection/pem_detectorsCheck3DRec
!!
!! NAME
!!
!!  pem_detectorsCheck3DRec
!!
!! SYNOPSIS
!!
!!  call pem_detectorsCheck3DRec ()
!!
!! DESCRIPTION
!!
!!  Checks the collected detectors data for those geometries consisting formally of 3D rectangular
!!  grids (cartesian). All checks which depend on domain grid details should go in here.
!!  Currently it contains the following:
!!
!!         1) Check, if all detector screen areas are completely outside of the domain.
!!
!!         2) Check, if the detector normal vector points away from the domain center.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine pem_detectorsCheck3DRec ()

  use Driver_interface,      ONLY : Driver_abortFlash

  use ProtonEmission_data,   ONLY : pem_detectors,         &
                                    pem_domainXmin,        &
                                    pem_domainXmax,        &
                                    pem_domainYmin,        &
                                    pem_domainYmax,        &
                                    pem_domainZmin,        &
                                    pem_domainZmax,        &
                                    pem_numberOfDetectors
  
  implicit none

#include "Flash.h"
#include "ProtonEmission.h"
#include "constants.h"

  logical :: inDomain

  integer :: detector

  real    :: cX, cY, cZ
  real    :: dX, dY, dZ
  real    :: k1, k2, k3, k4
  real    :: kxmin, kxmax, kymin, kymax, kzmin, kzmax
  real    :: nX, nY, nZ
  real    :: scalarProduct
  real    :: sideLength, sideLengthHalf
  real    :: uXx, uXy, uXz
  real    :: uYx, uYy, uYz
!
!
!     ...Loop over all detectors.
!
!
  do detector = 1, pem_numberOfDetectors

     cX         = pem_detectors (detector) % centerX
     cY         = pem_detectors (detector) % centerY
     cZ         = pem_detectors (detector) % centerZ
     nX         = pem_detectors (detector) % normalX
     nY         = pem_detectors (detector) % normalY
     nZ         = pem_detectors (detector) % normalZ
     sideLength = pem_detectors (detector) % sideLength
     uXx        = pem_detectors (detector) % axisXunitX
     uXy        = pem_detectors (detector) % axisXunitY
     uXz        = pem_detectors (detector) % axisXunitZ
     uYx        = pem_detectors (detector) % axisYunitX
     uYy        = pem_detectors (detector) % axisYunitY
     uYz        = pem_detectors (detector) % axisYunitZ

     sideLengthHalf = 0.5 * sideLength
!
!
!     ...Since the detector screens are square, the extremum values in each direction
!        correspond to one of the four corners. Using the center C global X,Y,Z coordinates
!        and the local screen x,y,z coordinates, each corner K has the following global
!        coordinate:
!
!                   K(X,Y,Z) = C(X,Y,Z) + S/2 * [+/- uX(x,y,z) +/- uY(x,y,z)]
!
!        where s is the screen's side length and u1,u2 are the unit axis vectors defining
!        the screen area:
!
!
!                                  - K\
!                                  | | \
!                                  | |  \
!                                  | |   \
!                                  | | uY|\
!                                  S |   | \          C = detector center
!                                  | |   |  \
!                      detector    | |   |   K        K = screen corners
!                                  | |   C   |
!                       screen     - K    \  |        S = screen side length
!                                     \    \ |
!                                      \  uX\|        uX,uY = screen unit vectors
!                                       \    |
!                                        \   |
!                                         \  |
!                                          \ |
!                                           K|
!
!
!        For each X,Y,Z component of the corners we need to find the maximum and the minimum
!        between the four corner values and compare it to the domain extensions.
!
!
     k1 = cX + sideLengthHalf * (   uXx + uYx)
     k2 = cX + sideLengthHalf * (   uXx - uYx)
     k3 = cX + sideLengthHalf * ( - uXx + uYx)
     k4 = cX + sideLengthHalf * ( - uXx - uYx)

     kxmin = min (k1,k2,k3,k4)
     kxmax = max (k1,k2,k3,k4)

     k1 = cY + sideLengthHalf * (   uXy + uYy)
     k2 = cY + sideLengthHalf * (   uXy - uYy)
     k3 = cY + sideLengthHalf * ( - uXy + uYy)
     k4 = cY + sideLengthHalf * ( - uXy - uYy)

     kymin = min (k1,k2,k3,k4)
     kymax = max (k1,k2,k3,k4)

     k1 = cZ + sideLengthHalf * (   uXz + uYz)
     k2 = cZ + sideLengthHalf * (   uXz - uYz)
     k3 = cZ + sideLengthHalf * ( - uXz + uYz)
     k4 = cZ + sideLengthHalf * ( - uXz - uYz)

     kzmin = min (k1,k2,k3,k4)
     kzmax = max (k1,k2,k3,k4)
!
!
!     ...Check, if detector screen area touches the domain.
!
!
     inDomain =      (kxmin >= pem_domainXmin) &
               .and. (kymin >= pem_domainYmin) &
               .and. (kzmin >= pem_domainZmin) &
               .and. (kxmax <= pem_domainXmax) &
               .and. (kymax <= pem_domainYmax) &
               .and. (kzmax <= pem_domainZmax)

     if (inDomain) then
         call Driver_abortFlash ("pem_detectorsCheck3DRec: Detector screen (partially) inside the domain!")
     end if
!
!
!     ...Check, if the normal vector points away from the domain center (i.e., the angle between
!        the domain -> detector center vector and the detector normal vector should not be more
!        than 90 degrees.
!
!
     dX = 0.5 * (pem_domainXmin + pem_domainXmax)    !
     dY = 0.5 * (pem_domainYmin + pem_domainYmax)    ! domain center coordinates
     dZ = 0.5 * (pem_domainZmin + pem_domainZmax)    !

     scalarProduct = (cX - dX) * nX + (cY - dY) * nY + (cZ - dZ) * nZ

     if (scalarProduct < 0.0) then
         call Driver_abortFlash ("pem_detectorsCheck3DRec: Detector normal vector points towards domain!")
     end if

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine pem_detectorsCheck3DRec
