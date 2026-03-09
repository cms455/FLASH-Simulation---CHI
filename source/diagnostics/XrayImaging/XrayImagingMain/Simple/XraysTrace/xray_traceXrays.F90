!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XraysTrace/xray_traceXrays
!!
!! NAME
!!
!!  xray_traceXrays
!!
!! SYNOPSIS
!!
!!  call xray_traceXrays ()
!!
!! DESCRIPTION
!!
!!  Follows the collection of all X-rays at this stage through all blocks on the
!!  current processor. This routine calls the appropriate subroutines according to
!!  the domain grid geometry specified.
!!
!! ARGUMENTS
!!
!!***

subroutine xray_traceXrays () 

  use Driver_interface,  ONLY : Driver_abortFlash

  use xray_interface,    ONLY : xray_traceXrays2DCyl3D, &
                                xray_traceXrays3DRec

  use XrayImaging_data,  ONLY : xray_3Din2D,       &
                                xray_gridGeometry, &
                                xray_XrayCount

  implicit none

#include "XrayImaging.h"
!
!
!     ...Select the appropriate subroutine.
!
!
  if (xray_XrayCount > 0) then

      select case (xray_gridGeometry)

      case (GRID_2DCYLINDRICAL)

        if (xray_3Din2D) then
            call xray_traceXrays2DCyl3D ()
        else
            call Driver_abortFlash ('[xray_traceXrays] ERROR: No X-ray tracing code for pure 2D cylindrical!')
        end if

      case (GRID_3DCARTESIAN)

        call xray_traceXrays3DRec ()

      case default

        call Driver_abortFlash ('[xray_traceXrays] ERROR: unsupported/unknown geometry')

      end select

  end if
!
!
!    ...Ready!
!
!
  return
end subroutine xray_traceXrays
