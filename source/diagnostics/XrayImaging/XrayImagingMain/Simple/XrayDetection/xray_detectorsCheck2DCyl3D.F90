!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayDetection/xray_detectorsCheck2DCyl3D
!!
!! NAME
!!
!!  xray_detectorsCheck2DCyl3D
!!
!! SYNOPSIS
!!
!!  call xray_detectorsCheck2DCyl3D ()
!!
!! DESCRIPTION
!!
!!  Checks the collected detectors data with respect to 2D cylindrical domains, which are
!!  implicitly 3D cylindrical domains. All checks which depend specifically on 2D cylindrical
!!  domain grid details should go in here. Currently it contains the following:
!!
!!         1) Check, if all detector screen areas are completely outside of the implicit
!!            3D cylindrical domain volume.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine xray_detectorsCheck2DCyl3D ()

  use Driver_interface,  ONLY : Driver_abortFlash

  use XrayImaging_data,  ONLY : xray_detectors,         &
                                xray_domainXmax,        &
                                xray_domainYmax,        &
                                xray_domainYmin,        &
                                xray_numberOfDetectors
  
  implicit none

#include "Flash.h"
#include "XrayImaging.h"
#include "constants.h"

  logical :: outOfDomain

  integer :: detector
  integer :: pixelI, pixelJ
  integer :: resolution

  real    :: cornerXmin, cornerXmax
  real    :: cornerYmin, cornerYmax
  real    :: cornerZmin, cornerZmax
  real    :: domainRsqr
  real    :: pixelIaxisX, pixelIaxisY, pixelIaxisZ
  real    :: pixelJaxisX, pixelJaxisY, pixelJaxisZ
  real    :: screenOriginX, screenOriginY, screenOriginZ
  real    :: screenX, screenY, screenZ, screenRsqr
!
!
!     ...Since the detector screens are square, the extremum values in each direction
!        correspond to one of the four corners. For each X,Y,Z component of the corners
!        we need to find the maximum and the minimum between the four corner values and
!        compare it to the implicit 3D cylindrical domain extensions.
!
!
  domainRsqr = xray_domainXmax * xray_domainXmax

  do detector = 1, xray_numberOfDetectors

     cornerXmin = min ( xray_detectors (detector) % cornerUpperRightX, &
                        xray_detectors (detector) % cornerUpperLeftX , &
                        xray_detectors (detector) % cornerLowerRightX, &
                        xray_detectors (detector) % cornerLowerLeftX   )

     cornerXmax = max ( xray_detectors (detector) % cornerUpperRightX, &
                        xray_detectors (detector) % cornerUpperLeftX , &
                        xray_detectors (detector) % cornerLowerRightX, &
                        xray_detectors (detector) % cornerLowerLeftX   )

     cornerYmin = min ( xray_detectors (detector) % cornerUpperRightY, &
                        xray_detectors (detector) % cornerUpperLeftY , &
                        xray_detectors (detector) % cornerLowerRightY, &
                        xray_detectors (detector) % cornerLowerLeftY   )

     cornerYmax = max ( xray_detectors (detector) % cornerUpperRightY, &
                        xray_detectors (detector) % cornerUpperLeftY , &
                        xray_detectors (detector) % cornerLowerRightY, &
                        xray_detectors (detector) % cornerLowerLeftY   )

     cornerZmin = min ( xray_detectors (detector) % cornerUpperRightZ, &
                        xray_detectors (detector) % cornerUpperLeftZ , &
                        xray_detectors (detector) % cornerLowerRightZ, &
                        xray_detectors (detector) % cornerLowerLeftZ   )

     cornerZmax = max ( xray_detectors (detector) % cornerUpperRightZ, &
                        xray_detectors (detector) % cornerUpperLeftZ , &
                        xray_detectors (detector) % cornerLowerRightZ, &
                        xray_detectors (detector) % cornerLowerLeftZ   )
!
!
!     ...Check, if detector screen bounding box is completely outside of the implicit 3D
!        cylindrical domain bounding box. Note, that while this is a very simple test, it
!        does not cover the cases where the bounding boxes overlap, but the 2D screen is
!        still completely outside the domain. An example of this situation would be if the
!        screen center is located very close to one of the 3D cylindrical domain circular
!        edges. In such a case the two bounding boxes overlap.
!
!
     outOfDomain =     (cornerXmin >   xray_domainXmax) &  !  bound box of 3D cylinder is:
                  .or. (cornerYmin >   xray_domainXmax) &  !         (R = radius)
                  .or. (cornerZmin >   xray_domainYmax) &  !
                  .or. (cornerXmax < - xray_domainXmax) &  !   x-axis -> from -R to +R
                  .or. (cornerYmax < - xray_domainXmax) &  !   y-axis -> from -R to +R
                  .or. (cornerZmax <   xray_domainYmin)    !   z-axis -> from -z to +z

     if (outOfDomain) then
         cycle                   ! current detector is ok, take next one
     end if
!
!
!     ...If bounding boxes overlap, make sure that the 2D screen is outside the domain 3D
!        cylinder. Analytically (from the 2D screen plane equation) this is very hard to check,
!        so we recurr to a brute force analysis by looping over all pixels in the screen and
!        checking, if their center coordinates lay outside the domain 3D cylinder.
!
!
     pixelIaxisX   = xray_detectors (detector) % pixelIaxisX
     pixelIaxisY   = xray_detectors (detector) % pixelIaxisY
     pixelIaxisZ   = xray_detectors (detector) % pixelIaxisZ
     pixelJaxisX   = xray_detectors (detector) % pixelJaxisX
     pixelJaxisY   = xray_detectors (detector) % pixelJaxisY
     pixelJaxisZ   = xray_detectors (detector) % pixelJaxisZ
     resolution    = xray_detectors (detector) % resolution
     screenOriginX = xray_detectors (detector) % cornerLowerLeftX
     screenOriginY = xray_detectors (detector) % cornerLowerLeftY
     screenOriginZ = xray_detectors (detector) % cornerLowerLeftZ

     Do pixelJ = 1,resolution     ! pixel (i,j)
     Do pixelI = 1,resolution     ! integer coordinates

        screenX = screenOriginX + pixelIaxisX * (real (pixelI) - 0.5) + pixelJaxisX * (real (pixelJ) - 0.5)
        screenY = screenOriginY + pixelIaxisY * (real (pixelI) - 0.5) + pixelJaxisY * (real (pixelJ) - 0.5)
        screenZ = screenOriginZ + pixelIaxisZ * (real (pixelI) - 0.5) + pixelJaxisZ * (real (pixelJ) - 0.5)

        screenRsqr = screenX * screenX + screenY * screenY

        outOfDomain =      (screenRsqr >      domainRsqr) &
                      .or. (screenZ    > xray_domainYmax) &
                      .or. (screenZ    < xray_domainYmin)

        if (.not.outOfDomain) then
             write (*,*) ' screenX = ',screenX
             write (*,*) ' screenY = ',screenY
             write (*,*) ' screenZ = ',screenZ
             call Driver_abortFlash ("xray_detectorsCheck2DCyl3D: Detector screen (partially) inside the domain!")
        end if

     end do
     end do

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine xray_detectorsCheck2DCyl3D
