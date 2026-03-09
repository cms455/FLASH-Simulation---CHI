!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/InteractionRegion/thsc_countIRcells
!!
!! NAME
!!
!!  thsc_countIRcells
!!
!! SYNOPSIS
!!
!!  call thsc_countIRcells (integer, intent (in) :: blockCount,
!!                          integer, intent (in) :: blockList (:))
!!
!! DESCRIPTION
!!
!!  Identifies and counts interaction region (IR) cells for all blocks on the current processor.
!!  This routine calls the appropriate subroutines according to the domain grid geometry specified.
!!
!! ARGUMENTS
!!
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!
!!***

subroutine thsc_countIRcells (blockCount, blockList)

  use Driver_interface,       ONLY : Driver_abortFlash
  use thsc_interface,         ONLY : thsc_countIRcells3DRec
  use ThomsonScattering_data, ONLY : thsc_gridGeometry

  implicit none

#include "constants.h"
#include "Flash.h"
#include "ThomsonScattering.h"

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
!
!
!     ...Select the appropriate subroutine.
!
!
  select case (thsc_gridGeometry)

    case (GRID_3DCARTESIAN)

      call thsc_countIRcells3DRec (blockCount, blockList)

    case default

      call Driver_abortFlash ('[thsc_countIRcells] ERROR: unknown geometry')

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_countIRcells
