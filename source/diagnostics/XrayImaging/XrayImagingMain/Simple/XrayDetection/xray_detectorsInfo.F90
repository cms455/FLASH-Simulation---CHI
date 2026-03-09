!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayDetection/xray_detectorsInfo
!!
!! NAME
!!
!!  xray_detectorsInfo
!!
!! SYNOPSIS
!!
!!  call xray_detectorsInfo ()
!!
!! DESCRIPTION
!!
!!  Generates information about the X-ray detectors for specific grid geometries. In here
!!  all detector information is generated that can be generated at initialization. This routine
!!  calls the appropriate subroutines according to the domain geometry specified. If the
!!  geometry does not figure inside this routine it simply does nothing and exits.
!!
!! ARGUMENTS
!!
!!***

subroutine xray_detectorsInfo ()

  use xray_interface,    ONLY : xray_detectorsInfo3DRec

  use XrayImaging_data,  ONLY : xray_3Din2D,      &
                                xray_gridGeometry

  implicit none

#include "XrayImaging.h"
!
!
!     ...Select the appropriate subroutine.
!
!
  select case (xray_gridGeometry)

    case (GRID_2DCYLINDRICAL)

      if (xray_3Din2D) then
          call xray_detectorsInfo3DRec ()
      end if

    case (GRID_3DCARTESIAN)

      call xray_detectorsInfo3DRec ()

    case default

      return

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine xray_detectorsInfo
