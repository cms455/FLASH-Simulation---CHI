!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayDetection/xray_detectorsCheck3DRec
!!
!! NAME
!!
!!  xray_detectorsCheck3DRec
!!
!! SYNOPSIS
!!
!!  call xray_detectorsCheck3DRec ()
!!
!! DESCRIPTION
!!
!!  Checks the collected detectors data for those geometries consisting formally of 3D rectangular
!!  grids (cartesian). All checks which depend on domain grid details should go in here.
!!  Currently it contains the following:
!!
!!         1) Check, if all detector screen areas are completely outside of the domain.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine xray_detectorsCheck3DRec ()

  use Driver_interface,  ONLY : Driver_abortFlash

  use XrayImaging_data,  ONLY : xray_detectors,         &
                                xray_domainXmax,        &
                                xray_domainXmin,        &
                                xray_domainYmax,        &
                                xray_domainYmin,        &
                                xray_domainZmax,        &
                                xray_domainZmin,        &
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
  real    :: pixelIaxisX, pixelIaxisY, pixelIaxisZ
  real    :: pixelJaxisX, pixelJaxisY, pixelJaxisZ
  real    :: screenOriginX, screenOriginY, screenOriginZ
  real    :: screenX, screenY, screenZ
!
!
!     ...Since the detector screens are square, the extremum values in each direction
!        correspond to one of the four corners. For each X,Y,Z component of the corners
!        we need to find the maximum and the minimum between the four corner values and
!        compare it to the domain extensions.
!
!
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
!     ...Check, if detector screen bounding box is completely outside of the domain bounding box.
!        Note, that while this is a very simple test, it does not cover the cases where the
!        bounding boxes overlap, but the 2D screen is still completely outside the domain.
!        An example of this situation would be if the screen center is located very close
!        to one of the domain corners. In such a case the two bounding boxes overlap.
!
!
     outOfDomain =     (cornerXmin > xray_domainXmax) &
                  .or. (cornerYmin > xray_domainYmax) &
                  .or. (cornerZmin > xray_domainZmax) &
                  .or. (cornerXmax < xray_domainXmin) &
                  .or. (cornerYmax < xray_domainYmin) &
                  .or. (cornerZmax < xray_domainZmin)

     if (outOfDomain) then
         cycle                   ! current detector is ok, take next one
     end if
!
!
!     ...If bounding boxes overlap, make sure that the 2D screen is outside the domain 3D box.
!        Analytically (from the 2D screen plane equation) this is very hard to check, so we
!        recurr to a brute force analysis by looping over all pixels in the screen and checking,
!        if their center coordinates lay outside the domain box.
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

        outOfDomain =      (screenX > xray_domainXmax) &
                      .or. (screenY > xray_domainYmax) &
                      .or. (screenZ > xray_domainZmax) &
                      .or. (screenX < xray_domainXmin) &
                      .or. (screenY < xray_domainYmin) &
                      .or. (screenZ < xray_domainZmin)

        if (.not.outOfDomain) then
             write (*,*) ' screenX = ',screenX
             write (*,*) ' screenY = ',screenY
             write (*,*) ' screenZ = ',screenZ
             call Driver_abortFlash ("xray_detectorsCheck3DRec: Detector screen (partially) inside the domain!")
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
end subroutine xray_detectorsCheck3DRec
