!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LaserBeams/thsc_beamsInfo
!!
!! NAME
!!
!!  thsc_beamsInfo
!!
!! SYNOPSIS
!!
!!  call thsc_beamsInfo ()
!!
!! DESCRIPTION
!!
!!  Generates information about the beams for specific grid geometries. In here all beam
!!  information is generated that can be generated at initialization. This routine calls
!!  the appropriate subroutines according to the domain geometry specified. If the geometry
!!  does not figure inside this routine it simply does nothing and exits.
!!
!! ARGUMENTS
!!
!!***

subroutine thsc_beamsInfo ()

  use thsc_interface,         ONLY : thsc_beamsInfo3DRec

  use ThomsonScattering_data, ONLY : thsc_gridGeometry, &
                                     thsc_3Din2D

  implicit none

#include "ThomsonScattering.h"
!
!
!     ...Select the appropriate subroutine.
!
!
  select case (thsc_gridGeometry)

    case (GRID_2DCYLINDRICAL)

      if (thsc_3Din2D) then
          call thsc_beamsInfo3DRec ()
      else
          call Driver_abortFlash("No thsc_beamsInfo2DRec ()")
      end if

    case (GRID_3DCARTESIAN)

      call thsc_beamsInfo3DRec ()

    case default

      return

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_beamsInfo
