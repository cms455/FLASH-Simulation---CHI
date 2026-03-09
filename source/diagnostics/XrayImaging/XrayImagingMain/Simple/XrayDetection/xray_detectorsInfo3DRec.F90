!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayDetection/xray_detectorsInfo3DRec
!!
!! NAME
!!
!!  xray_detectorsInfo3DRec
!!
!! SYNOPSIS
!!
!!  call xray_detectorsInfo3DRec ()
!!
!! DESCRIPTION
!!
!!  Generates information about the X-ray detectors placed in 3D rectangular (cartesian)
!!  space. In here all detector information is generated that can be generated at initialization.
!!  Currently it contains the following:
!!
!!         1) Calculate 1/2 and inverse of side length (for efficiency purposes) and the
!!            pixel width in unit of sidelength. Set the initial number of unprocessed X-rays.
!!
!!         2) Calculate the normal vector (if detector is aligned wrt to the X-ray origin).
!!
!!         3) Calculate the unit normal vector.
!!
!!         4) Calculate two orthogonal (i,j) axis unit vectors within the square screen
!!            plane of each detector, which will serve as a 2D cartesian local basis for
!!            the screen, located at the screen center.
!!
!!         5) Calculate the global coordinates of the four corners of each detector. The
!!            corners are labeled according to the direction they are located within the
!!            axis unit vectors when looking along the unit normal vector:
!!
!!                 right / left  label -> [+1,-1] direction of i axis unit vectors
!!                 upper / lower label -> [+1,-1] direction of j axis unit vectors
!!
!!         6) Calculate two orthogonal (i,j) axis pixel vectors within the square screen
!!            plane of each detector.
!!
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!***

subroutine xray_detectorsInfo3DRec ()

  use Driver_interface,  ONLY : Driver_abortFlash

  use Logfile_interface, ONLY : Logfile_stamp

  use XrayImaging_data,  ONLY : xray_3Din2D,                &
                                xray_badTiltingAxis,        &
                                xray_detectors,             &
                                xray_domainXmax,            &
                                xray_domainXmin,            &
                                xray_domainYmax,            &
                                xray_domainYmin,            &
                                xray_domainZmax,            &
                                xray_domainZmin,            &
                                xray_normalizedTolerance,   &
                                xray_numberOfDetectors,     &
                                xray_orthogonalTolerance

  implicit none

#include "XrayImaging.h"
#include "Flash.h"
#include "constants.h"

  character (len = 1) :: sideTiltingAxis

  logical :: alignWRTorigin

  integer :: detector
  integer :: resolution

  real    :: centerX, centerY, centerZ
  real    :: cornerLowerLeftX, cornerLowerLeftY, cornerLowerLeftZ
  real    :: cornerLowerRightX, cornerLowerRightY, cornerLowerRightZ
  real    :: cornerUpperLeftX, cornerUpperLeftY, cornerUpperLeftZ
  real    :: cornerUpperRightX, cornerUpperRightY, cornerUpperRightZ
  real    :: cosPhi, sinPhi
  real    :: dcx, dcy, dcz
  real    :: distance2Domain3DCenter
  real    :: distance2XrayOrigin
  real    :: domainX, domainY, domainZ
  real    :: normI, normJ
  real    :: normalLengthInv
  real    :: nProj, nProjInv
  real    :: nx, ny, nz, nxny, nxnz, nynz
  real    :: ocx, ocy, ocz
  real    :: originX, originY, originZ
  real    :: orthoIJ, orthoIn, orthoJn
  real    :: pixelWidth
  real    :: sideLength, sideLengthHalf
  real    :: sideTiltingAngle
  real    :: uIx, uIy, uIz
  real    :: uJx, uJy, uJz
!
!
!     ...Precalculate the 3D domain center coordinates.
!
!
  if (xray_3Din2D) then
      domainX = 0.0                                          ! this is the center of the
      domainY = 0.0                                          ! implicit 3D cylindrical domain
      domainZ = 0.5 * (xray_domainYmax + xray_domainYmin)    ! in 2D cylindrical FLASH domain
  else
      domainX = 0.5 * (xray_domainXmax + xray_domainXmin)
      domainY = 0.5 * (xray_domainYmax + xray_domainYmin)
      domainZ = 0.5 * (xray_domainZmax + xray_domainZmin)
  end if
!
!
!     ...Loop over all detectors.
!
!
  do detector = 1, xray_numberOfDetectors

     centerX = xray_detectors (detector) % centerX
     centerY = xray_detectors (detector) % centerY
     centerZ = xray_detectors (detector) % centerZ
     originX = xray_detectors (detector) % originX
     originY = xray_detectors (detector) % originY
     originZ = xray_detectors (detector) % originZ

     dcx = centerX - domainX    ! vector pointing from the 3D domain center to detector center
     dcy = centerY - domainY
     dcz = centerZ - domainZ

     ocx = centerX - originX    ! vector pointing from X-ray origin to detector center
     ocy = centerY - originY
     ocz = centerZ - originZ

     distance2Domain3DCenter = sqrt (dcx * dcx + dcy * dcy + dcz * dcz)
     distance2XrayOrigin     = sqrt (ocx * ocx + ocy * ocy + ocz * ocz)

     xray_detectors (detector) % distance2Domain3DCenter = distance2Domain3DCenter
     xray_detectors (detector) % distance2XrayOrigin     = distance2XrayOrigin
!
!
!     ...Calculate 1/2 and inverse of the detectors side length. This avoids having to
!        recompute it for each X-ray during screen detection. Set the number of unprocessed
!        X-rays. This is initially equal to the resolution squared, since each detector
!        pixel represents 1 X-ray.
!
!
     resolution     = xray_detectors (detector) % resolution
     sideLength     = xray_detectors (detector) % sideLength
     sideLengthHalf = 0.5 * sideLength
     pixelWidth     = 1.0 / real (resolution)

     xray_detectors (detector) % pixelWidth       = pixelWidth
     xray_detectors (detector) % sideLengthHalf   = sideLengthHalf
     xray_detectors (detector) % sideLengthInv    = 1.0 / sideLength
     xray_detectors (detector) % unprocessedXrays = resolution * resolution
!
!
!     ...If the detector should be aligned wrt the X-ray origin, calculate the unit normal
!        vector along the line connecting the X-ray origin and the center of the detector
!        screen. Otherwise form the unit normal vector from the normal vector.
!
!
     alignWRTorigin = xray_detectors (detector) % alignWRTorigin

     if (alignWRTorigin) then

         normalLengthInv = 1.0 / distance2XrayOrigin

         nx = ocx * normalLengthInv
         ny = ocy * normalLengthInv
         nz = ocz * normalLengthInv

     else

         nx = xray_detectors (detector) % normalX
         ny = xray_detectors (detector) % normalY
         nz = xray_detectors (detector) % normalZ

         normalLengthInv = 1.0 / sqrt (nx * nx + ny * ny + nz * nz)

         nx = nx * normalLengthInv
         ny = ny * normalLengthInv
         nz = nz * normalLengthInv

     end if

     xray_detectors (detector) % normalX = nx
     xray_detectors (detector) % normalY = ny
     xray_detectors (detector) % normalZ = nz
!
!
!     ...Set up 2 orthogonal unit vectors uI and uJ (the 2D detector screen basis vectors) in
!        terms of the local x,y,z-coordinate system, whose origin coincides with center location
!        of the detector screen:
!
!
!                                    |\
!                                    | \
!                                    |  \
!                                    |   \
!                                    | uJ|\
!                                    |   | \                C = detector center
!                                    |   |  \
!                      detector      |   |   |
!                                    |   C---|---> n        n = normal unit vector
!                       screen       \    \  |
!                                     \    \ |
!                                      \  uI\|        uI,uJ,n = form a right hand rule
!                                       \    |                  orthogonal vector system:
!                                        \   |                      n = uJ x uI
!                                         \  |
!                                          \ |
!                                           \|
!
!
!        The j unit vector uJ will be aligned and tilted with respect to the tilting axis
!        (one of the global X,Y,Z axis). The tilting angle A is defined as follows: 1) initially
!        (tilting angle = 0) the three vectors uJ, n and the tilting axis are coplanar, 2) the
!        tilting angle is the clockwise angle rotation of uJ from the tilting axis along the
!        normal vector n:
!
!
!                                 tilting
!                                  axis
!                                    |
!                                    |     uJ           This view is along the tail T of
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
     sideTiltingAngle = xray_detectors (detector) % sideTiltingAngle
     sideTiltingAxis  = xray_detectors (detector) % sideTiltingAxis

     sinPhi = sin (sideTiltingAngle)          ! tilting angle is in radians here
     cosPhi = cos (sideTiltingAngle)

     select case (sideTiltingAxis)

     case ('x')

       nxny  = nx * ny
       nxnz  = nx * nz
       nProj = sqrt (ny * ny + nz * nz)

       if (nProj == 0.0) then
           call Driver_abortFlash ("xray_detectorsInfo3DRec: Impossible detector tilting x-axis!")
       else if (nProj < xray_badTiltingAxis) then
           call Logfile_stamp ('Bad detector tilting axis, but will proceed...','[xray_detectorsInfo3DRec]')
       end if

       nProjInv = 1.0 / nProj

       uIx =  - nProj * sinPhi
       uIy = nProjInv * (  nxny * sinPhi  +  nz * cosPhi)
       uIz = nProjInv * (  nxnz * sinPhi  -  ny * cosPhi)

       uJx =    nProj * cosPhi
       uJy = nProjInv * (- nxny * cosPhi  +  nz * sinPhi)
       uJz = nProjInv * (- nxnz * cosPhi  -  ny * sinPhi)

     case ('y')

       nxny  = nx * ny
       nynz  = ny * nz
       nProj = sqrt (nx * nx + nz * nz)

       if (nProj == 0.0) then
           call Driver_abortFlash ("xray_detectorsInfo3DRec: Impossible detector tilting y-axis!")
       else if (nProj < xray_badTiltingAxis) then
           call Logfile_stamp ('Bad detector tilting axis, but will proceed...','[xray_detectorsInfo3DRec]')
       end if

       nProjInv = 1.0 / nProj

       uIx = nProjInv * (  nxny * sinPhi  -  nz * cosPhi)
       uIy =  - nProj * sinPhi
       uIz = nProjInv * (  nynz * sinPhi  +  nx * cosPhi)

       uJx = nProjInv * (- nxny * cosPhi  -  nz * sinPhi)
       uJy =    nProj * cosPhi
       uJz = nProjInv * (- nynz * cosPhi  +  nx * sinPhi)

     case ('z')

       nxnz  = nx * nz
       nynz  = ny * nz
       nProj = sqrt (nx * nx + ny * ny)

       if (nProj == 0.0) then
           call Driver_abortFlash ("xray_detectorsInfo3DRec: Impossible detector tilting z-axis!")
       else if (nProj < xray_badTiltingAxis) then
           call Logfile_stamp ('Bad detector tilting axis, but will proceed...','[xray_detectorsInfo3DRec]')
       end if

       nProjInv = 1.0 / nProj

       uIx = nProjInv * (  nxnz * sinPhi  +  ny * cosPhi)
       uIy = nProjInv * (  nynz * sinPhi  -  nx * cosPhi)
       uIz =  - nProj * sinPhi

       uJx = nProjInv * (- nxnz * cosPhi  +  ny * sinPhi)
       uJy = nProjInv * (- nynz * cosPhi  -  nx * sinPhi)
       uJz =    nProj * cosPhi

     case default

       call Driver_abortFlash ("xray_detectorsInfo3DRec: Invalid detector tilting axis!")

     end select
!
!
!     ...Unit vector components are ready. Check for unit vector conditions and if ok
!        store into detectors array.
!
!
     normI   = uIx * uIx  +  uIy * uIy  +  uIz * uIz
     normJ   = uJx * uJx  +  uJy * uJy  +  uJz * uJz
     orthoIJ = uIx * uJx  +  uIy * uJy  +  uIz * uJz
     orthoIn = uIx *  nx  +  uIy *  ny  +  uIz *  nz
     orthoJn = uJx *  nx  +  uJy *  ny  +  uJz *  nz

     if (     (normI > 1.0 + xray_normalizedTolerance) &
         .or. (normI < 1.0 - xray_normalizedTolerance) ) then
          call Driver_abortFlash ("xray_detectorsInfo3DRec: Unit vector i not normalized!")
     end if

     if (     (normJ > 1.0 + xray_normalizedTolerance) &
         .or. (normJ < 1.0 - xray_normalizedTolerance) ) then
          call Driver_abortFlash ("xray_detectorsInfo3DRec: Unit vector j not normalized!")
     end if

     if (     (orthoIJ >   xray_orthogonalTolerance) &
         .or. (orthoIJ < - xray_orthogonalTolerance) ) then
          call Driver_abortFlash ("xray_detectorsInfo3DRec: Unit vectors i,j not orthogonal!")
     end if

     if (     (orthoIn >   xray_orthogonalTolerance) &
         .or. (orthoIn < - xray_orthogonalTolerance) ) then
          call Driver_abortFlash ("xray_detectorsInfo3DRec: Unit i and normal vector not orthogonal!")
     end if

     if (     (orthoJn >   xray_orthogonalTolerance) &
         .or. (orthoJn < - xray_orthogonalTolerance) ) then
          call Driver_abortFlash ("xray_detectorsInfo3DRec: Unit j and normal vector not orthogonal!")
     end if

     xray_detectors (detector) % unitIaxisX = uIx
     xray_detectors (detector) % unitIaxisY = uIy
     xray_detectors (detector) % unitIaxisZ = uIz
     xray_detectors (detector) % unitJaxisX = uJx
     xray_detectors (detector) % unitJaxisY = uJy
     xray_detectors (detector) % unitJaxisZ = uJz
!
!
!     ...Calculate the global coordinates of the four corners. Using the center C global
!        X,Y,Z coordinates and the local screen x,y,z coordinates, each corner K has the
!        following global coordinate:
!
!                   K (X,Y,Z) = C (X,Y,Z) + S/2 * [+/- uI (x,y,z) +/- uJ (x,y,z)]
!
!        where S is the screen's side length and uI,uJ are the unit axis vectors defining
!        the screen area:
!
!
!                                   K4\
!                                    | \
!                                    |  \
!                                    |   \
!                                    | uJ|\
!                                  S |   | \             C = detector center
!                                    |   |  \            S = screen side length
!                      detector      |   |   K1          n = normal unit vector
!                                    |   C---|---> n     K1 = upper right corner
!                       screen      K3    \  |           K2 = lower right corner
!                                     \    \ |           K3 = lower  left corner
!                                      \  uI\|           K4 = upper  left corner
!                                       \    |           uI,uJ = screen unit vectors
!                                        \   |
!                                         \  |
!                                          \ |
!                                           \K2
!
!
     cornerUpperRightX = centerX + sideLengthHalf * ( + uIx + uJx)
     cornerUpperRightY = centerY + sideLengthHalf * ( + uIy + uJy)
     cornerUpperRightZ = centerZ + sideLengthHalf * ( + uIz + uJz)
     cornerLowerRightX = centerX + sideLengthHalf * ( + uIx - uJx)
     cornerLowerRightY = centerY + sideLengthHalf * ( + uIy - uJy)
     cornerLowerRightZ = centerZ + sideLengthHalf * ( + uIz - uJz)
     cornerUpperLeftX  = centerX + sideLengthHalf * ( - uIx + uJx)
     cornerUpperLeftY  = centerY + sideLengthHalf * ( - uIy + uJy)
     cornerUpperLeftZ  = centerZ + sideLengthHalf * ( - uIz + uJz)
     cornerLowerLeftX  = centerX + sideLengthHalf * ( - uIx - uJx)
     cornerLowerLeftY  = centerY + sideLengthHalf * ( - uIy - uJy)
     cornerLowerLeftZ  = centerZ + sideLengthHalf * ( - uIz - uJz)

     xray_detectors (detector) % cornerUpperRightX = cornerUpperRightX
     xray_detectors (detector) % cornerUpperRightY = cornerUpperRightY
     xray_detectors (detector) % cornerUpperRightZ = cornerUpperRightZ
     xray_detectors (detector) % cornerLowerRightX = cornerLowerRightX
     xray_detectors (detector) % cornerLowerRightY = cornerLowerRightY
     xray_detectors (detector) % cornerLowerRightZ = cornerLowerRightZ
     xray_detectors (detector) % cornerUpperLeftX  = cornerUpperLeftX
     xray_detectors (detector) % cornerUpperLeftY  = cornerUpperLeftY
     xray_detectors (detector) % cornerUpperLeftZ  = cornerUpperLeftZ
     xray_detectors (detector) % cornerLowerLeftX  = cornerLowerLeftX
     xray_detectors (detector) % cornerLowerLeftY  = cornerLowerLeftY
     xray_detectors (detector) % cornerLowerLeftZ  = cornerLowerLeftZ
!
!
!     ...Calculate the detector i and j pixel vector local coordiate components. Each pixel
!        is directed the same way in space and each pixel will have the same local coordinate
!        components.
!
!
     xray_detectors (detector) % pixelIaxisX = (cornerLowerRightX - cornerLowerLeftX) * pixelWidth
     xray_detectors (detector) % pixelIaxisY = (cornerLowerRightY - cornerLowerLeftY) * pixelWidth
     xray_detectors (detector) % pixelIaxisZ = (cornerLowerRightZ - cornerLowerLeftZ) * pixelWidth
     xray_detectors (detector) % pixelJaxisX = (cornerUpperLeftX  - cornerLowerLeftX) * pixelWidth
     xray_detectors (detector) % pixelJaxisY = (cornerUpperLeftY  - cornerLowerLeftY) * pixelWidth
     xray_detectors (detector) % pixelJaxisZ = (cornerUpperLeftZ  - cornerLowerLeftZ) * pixelWidth

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine xray_detectorsInfo3DRec
