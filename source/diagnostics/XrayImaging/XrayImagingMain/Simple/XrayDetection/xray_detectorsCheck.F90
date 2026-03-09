!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayDetection/xray_detectorsCheck
!!
!! NAME
!!
!!  xray_detectorsCheck
!!
!! SYNOPSIS
!!
!!  call xray_detectorsCheck ()
!!
!! DESCRIPTION
!!
!!  Checks the collected detectors data for specific grid geometries. This routine calls the
!!  appropriate subroutines according to the domain geometry specified. If the geometry does not
!!  figure inside this routine it simply does nothing and exits.
!!
!! ARGUMENTS
!!
!!***

subroutine xray_detectorsCheck ()

  use xray_interface,    ONLY : xray_detectorsCheck2DCyl3D, &
                                xray_detectorsCheck3DRec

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
          call xray_detectorsCheck2DCyl3D ()
      end if

    case (GRID_3DCARTESIAN)

      call xray_detectorsCheck3DRec ()

    case default

      return

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine xray_detectorsCheck
