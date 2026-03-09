!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_updateRays
!!
!! NAME
!!
!!  thsc_updateRays
!!
!! SYNOPSIS
!!
!!  call thsc_updateRays (logical (in) :: doMove)
!!
!! DESCRIPTION
!!
!!  This routine updates the block ID info of the current set of rays.
!!  It consists of four stages:
!!
!!                   i) sort ray array on old block ID
!!                  ii) move ray array to new block ID
!!                 iii) sort ray array on new block ID
!!                  iv) extract new block ID info
!!
!!  When it is certain, that the old blockID's are still valid, then
!!  there is the option of calling this routine and having it execute
!!  only steps i) and iv). All nonexistent rays will be removed (i.e.
!!  placed at the very end of the rays array).
!!
!! ARGUMENTS
!!
!!  doMove : logical keyword to invoke movement of the rays (if false -> no move)
!!
!! NOTES
!!
!!***

subroutine thsc_updateRays (doMove)

  use Driver_interface,       ONLY : Driver_abortFlash

  use Grid_interface,         ONLY : Grid_moveParticles, &
                                     Grid_sortParticles

  use thsc_interface,         ONLY : thsc_printRaysData,  &
                                     thsc_raysBlockIDInfo

  use ThomsonScattering_data, ONLY : thsc_globalComm,         &
                                     thsc_globalMe,           &
                                     thsc_particleIndexCount, &
                                     thsc_particleIndexList,  &
                                     thsc_maxRayCount,        &
                                     thsc_rayCount,           &
                                     thsc_rays,               &
                                     thsc_rayDeterminism

#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Flash.h"
#include "ThomsonScattering.h"

  logical, intent (in) :: doMove

  integer :: raysPerBlk  (1:MAXBLOCKS,1:1)
!
!
!     ...1st step (easy): sort the rays array. All nonexistent rays get moved to
!                         the end of the array. The number of active rays (thsc_rayCount)
!                         gets updated. The block ID of the rays is meaningless at
!                         this stage, since the rays have been moved through that
!                         block and are now in a different block.
!
!
  call Grid_sortParticles (thsc_rays,        &
                           TRAY_ATTRCOUNT,   &
                           thsc_rayCount,    &
                           1,                &
                           thsc_maxRayCount, &
                           raysPerBlk,       &
                           TRAY_BLCK         )
!
!
!     ...2nd step (hard): determines the new block ID of the rays using their
!                         current coordinates. Since each processor is associated with
!                         a fixed set of blocks (and thus their ID's), the number of
!                         active rays (thsc_rayCount) gets updated again.
!
!
  if (doMove) then

!      call thsc_printRaysData ('beforeGridMove',thsc_globalMe)

      call Grid_moveParticles (thsc_rays,               &
                               TRAY_ATTRCOUNT,          &
                               thsc_maxRayCount,        &
                               thsc_rayCount,           &
                               thsc_particleIndexList,  &
                               thsc_particleIndexCount, &
                               thsc_rayDeterminism      )

!      call thsc_printRaysData ('afterGridMove',thsc_globalMe)

!     call mpi_barrier (thsc_globalComm, error)
!     call Driver_abortFlash ("Stopped FLASH smoothly!")
!
!
!     ...3rd step (easy): sort the rays array again (just in case, maybe this is not
!                         needed and the 2nd step takes care of that automatically.
!
!

      if (thsc_rayCount > 0) then

          call Grid_sortParticles (thsc_rays,        &
                                   TRAY_ATTRCOUNT,   &
                                   thsc_rayCount,    &
                                   1,                &
                                   thsc_maxRayCount, &
                                   raysPerBlk,       &
                                   TRAY_BLCK         )
      end if

  end if
!
!
!     ...4th step (easy): extract the block info of the rays array to get ready
!                         for the block ray tracing step.
!
!
  if (thsc_rayCount > 0) then
      call thsc_raysBlockIDInfo ()
  end if
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_updateRays
