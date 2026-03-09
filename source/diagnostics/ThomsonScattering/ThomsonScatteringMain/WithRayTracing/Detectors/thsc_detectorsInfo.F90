!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Detectors/thsc_detectorsInfo
!!
!! NAME
!!
!!  thsc_detectorsInfo
!!
!! SYNOPSIS
!!
!!  call thsc_detectorsInfo ()
!!
!! DESCRIPTION
!!
!!  Generates information about the detectors for specific grid geometries. In here all detector
!!  information is generated that can be generated at initialization. This routine calls
!!  the appropriate subroutines according to the domain geometry specified. If the geometry
!!  does not figure inside this routine it simply does nothing and exits.
!!
!! ARGUMENTS
!!
!!***

subroutine thsc_detectorsInfo ()

  use thsc_interface,          ONLY : thsc_detectorsInfo3DRec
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

      call thsc_detectorsInfo3DRec ()

    case default

      return

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_detectorsInfo
