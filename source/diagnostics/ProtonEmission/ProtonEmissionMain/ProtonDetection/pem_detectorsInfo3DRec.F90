!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonDetection/pem_detectorsInfo3DRec
!!
!! NAME
!!
!!  pem_detectorsInfo3DRec
!!
!! SYNOPSIS
!!
!!  call pem_detectorsInfo3DRec ()
!!
!! DESCRIPTION
!!
!!  Generates information about the proton detectors placed in 3D rectangular (cartesian)
!!  space. In here all detector information is generated that can be generated at initialization.
!!  Currently it contains the following:
!!
!!         1) Calculate 1/2 and inverse of side length (for efficiency purposes).
!!
!!         2) Calculate the unit normal vector.
!!
!!         3) If a pinhole was detected (pinhole radius > 0), calculate the (x,y,z) position of the
!!            pinhole center from the center coordinates of the detector and the distance of the pinhole
!!            center from the detector center. The pinhole is always placed such that it is between
!!            the domain and the detector screen, i.e. the position of the pinhole is in the opposite
!!            direction of the detector screen normal vector.
!!
!!         4) Calculate two orthogonal (x,y) axis unit vectors within the square screen
!!            plane of each detector, which will serve as a 2D cartesian local basis for
!!            the screen, located at the screen center.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!***

subroutine pem_detectorsInfo3DRec ()

  use Driver_interface,     ONLY : Driver_abortFlash

  use Logfile_interface,    ONLY : Logfile_stamp

  use ProtonEmission_data,  ONLY : pem_badTiltingAxis,        &
                                   pem_detectors,             &
                                   pem_domainXmax,            &
                                   pem_domainXmin,            &
                                   pem_domainYmax,            &
                                   pem_domainYmin,            &
                                   pem_domainZmax,            &
                                   pem_domainZmin,            &
                                   pem_normalizedTolerance,   &
                                   pem_numberOfDetectors,     &
                                   pem_orthogonalTolerance

  implicit none

#include "ProtonEmission.h"
#include "Flash.h"
#include "constants.h"

  character (len = 1) :: sideTiltingAxis

  integer :: detector

  real    :: cosPhi, sinPhi
  real    :: cx, cy, cz
  real    :: normX, normY
  real    :: normalLengthInv
  real    :: nProj, nProjInv
  real    :: nx, ny, nz, nxny, nxnz, nynz
  real    :: orthoXY, orthoXn, orthoYn
  real    :: pd, px, py, pz
  real    :: sideLength
  real    :: sideTiltingAngle
  real    :: uXx, uXy, uXz
  real    :: uYx, uYy, uYz
!
!
!     ...Loop over all detectors.
!
!
  do detector = 1, pem_numberOfDetectors
!
!
!     ...Calculate 1/2 and inverse of the detectors side length. This avoids having to
!        recompute it for each proton during screen detection.
!
!
     sideLength = pem_detectors (detector) % sideLength

     pem_detectors (detector) % sideLengthHalf = 0.5 * sideLength
     pem_detectors (detector) % sideLengthInv  = 1.0 / sideLength
!
!
!     ...Calculate the unit normal vector from the normal vector.
!
!
     nx = pem_detectors (detector) % normalX
     ny = pem_detectors (detector) % normalY
     nz = pem_detectors (detector) % normalZ

     normalLengthInv = 1.0 / sqrt (nx * nx + ny * ny + nz * nz)

     nx = nx * normalLengthInv
     ny = ny * normalLengthInv
     nz = nz * normalLengthInv

     pem_detectors (detector) % normalX = nx
     pem_detectors (detector) % normalY = ny
     pem_detectors (detector) % normalZ = nz
!
!
!     ...If a pinhole is present, calculate the pinhole center coordinates.
!
!
     if (pem_detectors (detector) % pinholeRadius > 0.0) then

         cx = pem_detectors (detector) % centerX
         cy = pem_detectors (detector) % centerY
         cz = pem_detectors (detector) % centerZ
         pd = pem_detectors (detector) % pinholeDist2Det

         px = cx - pd * nx     !
         py = cy - pd * ny     ! minus sign ensures pinhole placement opposite of normal vector
         pz = cz - pd * nz     !

         pem_detectors (detector) % pinholeX = px
         pem_detectors (detector) % pinholeY = py
         pem_detectors (detector) % pinholeZ = pz

     end if
!
!
!     ...Set up 2 orthogonal unit vectors uX and uY (the 2D detector screen basis vectors) in
!        terms of the local x,y,z-coordinate system, whose origin coincides with center location
!        of the detector screen:
!
!
!                                    |\
!                                    | \
!                                    |  \
!                                    |   \
!                                    | uY|\
!                                    |   | \                C = detector center
!                                    |   |  \
!                      detector      |   |   |
!                                    |   C---|---> n        n = normal unit vector
!                       screen       \    \  |
!                                     \    \ |
!                                      \  uX\|        uX,uY,n = form a right hand rule
!                                       \    |                  orthogonal vector system:
!                                        \   |                      n = uY x uX
!                                         \  |
!                                          \ |
!                                           \|
!
!
!        The Y unit vector uY will be aligned and tilted with respect to the tilting axis
!        (one of the global X,Y,Z axis). The tilting angle A is defined as follows: 1) initially
!        (tilting angle = 0) the three vectors uY, n and the tilting axis are coplanar, 2) the
!        tilting angle is the clockwise angle rotation of uY from the tilting axis along the
!        normal vector n:
!
!
!                                 tilting
!                                  axis
!                                    |
!                                    |     uY           This view is along the tail T of
!                                    |     /            the normal vector.
!                                    |    /
!                                    | A /
!                                    |  /
!                                    | /
!                                    |/
!                                    T (n)
!
!        In case the tilting axis is parallel to the normal vector, the tilting angle becomes
!        undefined and another tilting axis must be chosen. The code below checks this and
!        informs the user.
!
!
     sideTiltingAngle = pem_detectors (detector) % sideTiltingAngle
     sideTiltingAxis  = pem_detectors (detector) % sideTiltingAxis

     sinPhi = sin (sideTiltingAngle)          ! tilting angle is in radians here
     cosPhi = cos (sideTiltingAngle)

     select case (sideTiltingAxis)

     case ('x')

       nxny  = nx * ny
       nxnz  = nx * nz
       nProj = sqrt (ny * ny + nz * nz)

       if (nProj == 0.0) then
           call Driver_abortFlash ("pem_detectorsInfo3DRec: Impossible detector tilting x-axis!")
       else if (nProj < pem_badTiltingAxis) then
           call Logfile_stamp ('Bad detector tilting axis, but will proceed...','[pem_detectorsInfo3DRec]')
       end if

       nProjInv = 1.0 / nProj

       uXx =  - nProj * sinPhi
       uXy = nProjInv * (  nxny * sinPhi  +  nz * cosPhi)
       uXz = nProjInv * (  nxnz * sinPhi  -  ny * cosPhi)

       uYx =    nProj * cosPhi
       uYy = nProjInv * (- nxny * cosPhi  +  nz * sinPhi)
       uYz = nProjInv * (- nxnz * cosPhi  -  ny * sinPhi)

     case ('y')

       nxny  = nx * ny
       nynz  = ny * nz
       nProj = sqrt (nx * nx + nz * nz)

       if (nProj == 0.0) then
           call Driver_abortFlash ("pem_detectorsInfo3DRec: Impossible detector tilting y-axis!")
       else if (nProj < pem_badTiltingAxis) then
           call Logfile_stamp ('Bad detector tilting axis, but will proceed...','[pem_detectorsInfo3DRec]')
       end if

       nProjInv = 1.0 / nProj

       uXx = nProjInv * (  nxny * sinPhi  -  nz * cosPhi)
       uXy =  - nProj * sinPhi
       uXz = nProjInv * (  nynz * sinPhi  +  nx * cosPhi)

       uYx = nProjInv * (- nxny * cosPhi  -  nz * sinPhi)
       uYy =    nProj * cosPhi
       uYz = nProjInv * (- nynz * cosPhi  +  nx * sinPhi)

     case ('z')

       nxnz  = nx * nz
       nynz  = ny * nz
       nProj = sqrt (nx * nx + ny * ny)

       if (nProj == 0.0) then
           call Driver_abortFlash ("pem_detectorsInfo3DRec: Impossible detector tilting z-axis!")
       else if (nProj < pem_badTiltingAxis) then
           call Logfile_stamp ('Bad detector tilting axis, but will proceed...','[pem_detectorsInfo3DRec]')
       end if

       nProjInv = 1.0 / nProj

       uXx = nProjInv * (  nxnz * sinPhi  +  ny * cosPhi)
       uXy = nProjInv * (  nynz * sinPhi  -  nx * cosPhi)
       uXz =  - nProj * sinPhi

       uYx = nProjInv * (- nxnz * cosPhi  +  ny * sinPhi)
       uYy = nProjInv * (- nynz * cosPhi  -  nx * sinPhi)
       uYz =    nProj * cosPhi

     case default

       call Driver_abortFlash ("pem_detectorsInfo3DRec: Invalid detector tilting axis!")

     end select
!
!
!     ...unit vector components are ready. Check for unit vector conditions and if ok
!        store into detectors array.
!
!
     normX   = uXx * uXx  +  uXy * uXy  +  uXz * uXz
     normY   = uYx * uYx  +  uYy * uYy  +  uYz * uYz
     orthoXY = uXx * uYx  +  uXy * uYy  +  uXz * uYz
     orthoXn = uXx *  nx  +  uXy *  ny  +  uXz *  nz
     orthoYn = uYx *  nx  +  uYy *  ny  +  uYz *  nz

     if (     (normX > 1.0 + pem_normalizedTolerance) &
         .or. (normX < 1.0 - pem_normalizedTolerance) ) then
          call Driver_abortFlash ("pem_detectorsInfo3DRec: Axis X unit vector not normalized!")
     end if

     if (     (normY > 1.0 + pem_normalizedTolerance) &
         .or. (normY < 1.0 - pem_normalizedTolerance) ) then
          call Driver_abortFlash ("pem_detectorsInfo3DRec: Axis Y unit vector not normalized!")
     end if

     if (     (orthoXY >   pem_orthogonalTolerance) &
         .or. (orthoXY < - pem_orthogonalTolerance) ) then
          call Driver_abortFlash ("pem_detectorsInfo3DRec: Axis X,Y unit vectors not orthogonal!")
     end if

     if (     (orthoXn >   pem_orthogonalTolerance) &
         .or. (orthoXn < - pem_orthogonalTolerance) ) then
          call Driver_abortFlash ("pem_detectorsInfo3DRec: Axis X + detector normal vectors not orthogonal!")
     end if

     if (     (orthoYn >   pem_orthogonalTolerance) &
         .or. (orthoYn < - pem_orthogonalTolerance) ) then
          call Driver_abortFlash ("pem_detectorsInfo3DRec: Axis Y + detector normal vectors not orthogonal!")
     end if

     pem_detectors (detector) % axisXunitX = uXx
     pem_detectors (detector) % axisXunitY = uXy
     pem_detectors (detector) % axisXunitZ = uXz
     pem_detectors (detector) % axisYunitX = uYx
     pem_detectors (detector) % axisYunitY = uYy
     pem_detectors (detector) % axisYunitZ = uYz

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine pem_detectorsInfo3DRec
