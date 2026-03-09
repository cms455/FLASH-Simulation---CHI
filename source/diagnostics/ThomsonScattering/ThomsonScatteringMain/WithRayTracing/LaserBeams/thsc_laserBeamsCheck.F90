!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/LaserBeams/thsc_laserBeamsCheck
!!
!! NAME
!!
!!  thsc_laserBeamsCheck
!!
!! SYNOPSIS
!!
!!  call thsc_laserBeamsCheck ()
!!
!! DESCRIPTION
!!
!!  Checks the collected laser beams data for specific grid geometries. This routine calls the appropriate
!!  subroutines according to the domain geometry specified. If the geometry does not figure inside
!!  this routine it simply does nothing and exits.
!!
!! ARGUMENTS
!!
!!***

subroutine thsc_laserBeamsCheck ()

  use thsc_interface,          ONLY : thsc_laserBeamsCheck3DRec
  use ThomsonScattering_data,  ONLY : thsc_gridGeometry

  implicit none

#include "ThomsonScattering.h"
!
!
!     ...Select the appropriate subroutine.
!
!
  select case (thsc_gridGeometry)

    case (GRID_3DCARTESIAN)

      call thsc_laserBeamsCheck3DRec ()

    case default

      return

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_laserBeamsCheck
