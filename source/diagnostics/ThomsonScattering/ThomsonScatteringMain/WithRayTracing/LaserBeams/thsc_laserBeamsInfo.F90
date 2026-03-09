!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/LaserBeams/thsc_laserBeamsInfo
!!
!! NAME
!!
!!  thsc_laserBeamsInfo
!!
!! SYNOPSIS
!!
!!  call thsc_laserBeamsInfo ()
!!
!! DESCRIPTION
!!
!!  Generates information about the laser beams for specific grid geometries. In here all laser
!!  beam information is generated that can be generated at initialization. This routine calls
!!  the appropriate subroutines according to the domain geometry specified. If the geometry
!!  does not figure inside this routine it simply does nothing and exits.
!!
!! ARGUMENTS
!!
!!***

subroutine thsc_laserBeamsInfo ()

  use thsc_interface,          ONLY : thsc_laserBeamsInfo3DRec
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

      call thsc_laserBeamsInfo3DRec ()

    case default

      return

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_laserBeamsInfo
