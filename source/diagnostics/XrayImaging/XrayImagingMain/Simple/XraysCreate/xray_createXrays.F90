!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XraysCreate/xray_createXrays
!!
!! NAME
!!
!!  xray_createXrays
!!
!! SYNOPSIS
!!
!!  call xray_createXrays (integer, intent (in) :: blockCount,
!!                         integer, intent (in) :: blockList (:),
!!                         real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  X-ray creation routine. This routine calls the appropriate subroutines according to
!!  the domain grid geometry specified.
!!
!! ARGUMENTS
!!
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!  timeSimulation : current simulation time
!!
!!***

subroutine xray_createXrays (blockCount, blockList, timeSimulation)

  use Driver_interface,  ONLY : Driver_abortFlash

  use xray_interface,    ONLY : xray_createXrays2DCyl3D, &
                                xray_createXrays3DRec

  use XrayImaging_data,  ONLY : xray_3Din2D,      &
                                xray_gridGeometry

  implicit none

#include "XrayImaging.h"

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeSimulation
!
!
!     ...Select the appropriate subroutine.
!
!
  select case (xray_gridGeometry)

    case (GRID_2DCYLINDRICAL)

      if (xray_3Din2D) then
          call xray_createXrays2DCyl3D (blockCount, blockList, timeSimulation)
      else
          call Driver_abortFlash ('[xray_createXrays] ERROR: 2D cylindrical and no 3D in 2D!')
      end if

    case (GRID_3DCARTESIAN)

      call xray_createXrays3DRec (blockCount, blockList, timeSimulation)

    case default

      call Driver_abortFlash ('[xray_createXrays] ERROR: unsupported/unknown geometry')

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine xray_createXrays
