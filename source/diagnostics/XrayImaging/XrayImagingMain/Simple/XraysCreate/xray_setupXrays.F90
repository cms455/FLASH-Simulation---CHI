!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XraysCreate/xray_setupXrays
!!
!! NAME
!!
!!  xray_setupXrays
!!
!! SYNOPSIS
!!
!!  call xray_setupXrays ()
!!
!! DESCRIPTION
!!
!!  Sets up the X-rays, which means to allocate the needed X-ray array. The X-ray array
!!  is used to track the X-rays through the domain.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine xray_setupXrays ()

  use XrayImaging_data,  ONLY : xray_maxXrayCount, &
                                xray_Xrays

  implicit none

#include "XrayImaging.h"
!
!
!     ...Allocate the X-ray array.
!
!
  allocate (xray_Xrays (1:XRAY_ATTRCOUNT, 1:xray_maxXrayCount))
!
!
!     ...Ready!
!
!
  return
end subroutine xray_setupXrays
