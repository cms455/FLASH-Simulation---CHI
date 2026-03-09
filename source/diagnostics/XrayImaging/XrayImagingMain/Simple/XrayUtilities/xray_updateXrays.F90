!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayUtilities/xray_updateXrays
!!
!! NAME
!!
!!  xray_updateXrays
!!
!! SYNOPSIS
!!
!!  call xray_updateXrays (logical (in) :: doMove)
!!
!! DESCRIPTION
!!
!!  This routine updates the block ID info of the current set of X-rays.
!!  It consists of four stages:
!!
!!                   i) sort X-ray array on old block ID
!!                  ii) move X-ray array to new block ID
!!                 iii) sort X-ray array on new block ID
!!                  iv) extract new block ID info
!!
!!  When it is certain, that the old blockID's are still valid, then
!!  there is the option of calling this routine and having it execute
!!  only steps i) and iv). All nonexistent X-rays will be removed (i.e.
!!  placed at the very end of the X-rays array).
!!
!! ARGUMENTS
!!
!!  doMove : logical keyword to invoke movement of the X-rays (if false -> no move)
!!
!! NOTES
!!
!!***

subroutine xray_updateXrays (doMove)

  use Driver_interface, ONLY : Driver_abortFlash

  use Grid_interface,   ONLY : Grid_moveParticles, &
                               Grid_sortParticles

  use xray_interface,   ONLY : xray_printXraysData,  &
                               xray_xraysBlockIDInfo

  use XrayImaging_data, ONLY : xray_detectorsBatchNr,   &
                               xray_globalComm,         &
                               xray_globalMe,           &
                               xray_particleIndexCount, &
                               xray_particleIndexList,  &
                               xray_maxXrayCount,       &
                               xray_timeSimulation,     &
                               xray_XrayCount,          &
                               xray_Xrays,              &
                               xray_XrayDeterminism

#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Flash.h"
#include "XrayImaging.h"


  logical, intent (in) :: doMove

  integer :: xraysPerBlk (1:MAXBLOCKS,1:1)
!
!
!     ...1st step (easy): sort the X-rays array. All nonexistent X-rays get moved to
!                         the end of the array. The number of active X-rays (xray_XrayCount)
!                         gets updated. The block ID of the X-rays is meaningless at
!                         this stage, since the X-rays have been moved through that
!                         block and are now in a different block.
!
!
  call Grid_sortParticles (xray_Xrays,        &
                           XRAY_ATTRCOUNT,    &
                           xray_XrayCount,    &
                           1,                 &
                           xray_maxXrayCount, &
                           xraysPerBlk,       &
                           XRAY_BLCK          )
!
!
!     ...2nd step (hard): determines the new block ID of the X-rays using their
!                         current coordinates. Since each processor is associated with
!                         a fixed set of blocks (and thus their ID's), the number of
!                         active X-rays (xray_XrayCount) gets updated again.
!
!
  if (doMove) then

!      call xray_printXraysData (xray_detectorsBatchNr, &
!                                xray_globalMe,         &
!                                xray_timeSimulation,   &
!                                45                     )   ! this last number as a unique file tag

      call Grid_moveParticles (xray_Xrays,              &
                               XRAY_ATTRCOUNT,          &
                               xray_maxXrayCount,       &
                               xray_XrayCount,          &
                               xray_particleIndexList,  &
                               xray_particleIndexCount, &
                               xray_XrayDeterminism     )

!      call xray_printXraysData (xray_detectorsBatchNr, &
!                                xray_globalMe,         &
!                                xray_timeSimulation,   &
!                                46                     )   ! this last number as a unique file tag
!
!      call mpi_barrier (xray_globalComm, error)
!      call Driver_abortFlash ("Stopped FLASH smoothly!")
!
!
!     ...3rd step (easy): sort the X-rays array again (just in case, maybe this is not
!                         needed and the 2nd step takes care of that automatically.
!
!

      if (xray_XrayCount > 0) then

          call Grid_sortParticles (xray_Xrays,        &
                                   XRAY_ATTRCOUNT,    &
                                   xray_XrayCount,    &
                                   1,                 &
                                   xray_maxXrayCount, &
                                   xraysPerBlk,       &
                                   XRAY_BLCK          )
      end if

  end if
!
!
!     ...4th step (easy): extract the block info of the X-rays array to get ready
!                         for the block X-ray tracing step.
!
!
  if (xray_XrayCount > 0) then
      call xray_xraysBlockIDInfo ()
  end if
!
!
!     ...Ready!
!
!
  return
end subroutine xray_updateXrays
