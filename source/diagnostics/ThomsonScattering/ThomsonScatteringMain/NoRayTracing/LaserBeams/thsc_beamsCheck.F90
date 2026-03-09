!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LaserBeams/thsc_beamsCheck
!!
!! NAME
!!
!!  thsc_beamsCheck
!!
!! SYNOPSIS
!!
!!  call thsc_beamsCheck ()
!!
!! DESCRIPTION
!!
!!  Checks the collected beams data for specific grid geometries. This routine calls the appropriate
!!  subroutines according to the domain geometry specified. If the geometry does not figure inside
!!  this routine it simply does nothing and exits.
!!
!! ARGUMENTS
!!
!!***

subroutine thsc_beamsCheck ()

  use thsc_interface,         ONLY : thsc_beamsCheck2DCyl3D, &
                                     thsc_beamsCheck3DRec

  use ThomsonScattering_data,  ONLY : thsc_gridGeometry, &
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
          call thsc_beamsCheck2DCyl3D ()
      end if

    case (GRID_3DCARTESIAN)

      call thsc_beamsCheck3DRec ()

    case default

      return

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_beamsCheck
