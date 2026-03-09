!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LightDetection/thsc_detectorsCheck
!!
!! NAME
!!
!!  thsc_detectorsCheck
!!
!! SYNOPSIS
!!
!!  call thsc_detectorsCheck ()
!!
!! DESCRIPTION
!!
!!  Checks the collected detectors data for specific grid geometries. This routine calls the
!!  appropriate subroutines according to the domain geometry specified. If the geometry does not
!!  figure inside this routine it simply does nothing and exits.
!!
!! ARGUMENTS
!!  none
!!
!! NOTES
!!
!!  This currently does not do anything.
!!***

subroutine thsc_detectorsCheck ()

  use thsc_interface,        ONLY : thsc_detectorsCheck3DRec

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
!          call thsc_detectorsCheck2DCyl3D ()
      end if

    case (GRID_3DCARTESIAN)

      call thsc_detectorsCheck3DRec ()

    case default

      return

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_detectorsCheck
