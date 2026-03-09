!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/CreateRays/thsc_createDetectorRays
!!
!! NAME
!!
!!  thsc_createDetectorRays
!!
!! SYNOPSIS
!!
!!  call thsc_createDetectorRays (integer, intent (in) :: detector, 
!!                                integer, intent (in) :: blockCount, 
!!                                integer, intent (in) :: blockList (:))
!!
!! DESCRIPTION
!!
!!  Generates Thomson scattering detector rays for the detector and places them in their initial blocks.
!!  This routine calls the appropriate subroutines according to the domain grid geometry specified.
!!
!! ARGUMENTS
!!
!!  detector       : the detector ID
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!
!!***

subroutine thsc_createDetectorRays (detector, blockCount, blockList)

  use Driver_interface,       ONLY : Driver_abortFlash
  use thsc_interface,         ONLY : thsc_createDetectorRays3DRec
  use ThomsonScattering_data, ONLY : thsc_gridGeometry

  implicit none

#include "ThomsonScattering.h"

  integer, intent (in) :: detector
  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
!
!
!     ...Select the appropriate subroutine.
!
!
  select case (thsc_gridGeometry)

    case (GRID_3DCARTESIAN)

      call thsc_createDetectorRays3DRec (detector, blockCount, blockList)

    case default

      call Driver_abortFlash ('[thsc_createDetectorRays] ERROR: unknown geometry')

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_createDetectorRays
