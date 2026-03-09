!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_updateProtons
!!
!! NAME
!!
!!  pem_updateProtons
!!
!! SYNOPSIS
!!
!!  call pem_updateProtons (logical (in) :: doMove)
!!
!! DESCRIPTION
!!
!!  This routine updates the block ID info of the current set of emission protons.
!!  It consists of four stages:
!!
!!                   i) sort proton array on old block ID
!!                  ii) move proton array to new block ID
!!                 iii) sort proton array on new block ID
!!                  iv) extract new block ID info
!!
!!  When it is certain, that the old blockID's are still valid, then
!!  there is the option of calling this routine and having it execute
!!  only steps i) and iv). All nonexistent protons will be removed (i.e.
!!  placed at the very end of the protons array).
!!
!! ARGUMENTS
!!
!!  doMove : logical keyword to invoke movement of the protons (if false -> no move)
!!
!! NOTES
!!
!!***

subroutine pem_updateProtons (doMove)

  use Driver_interface,    ONLY : Driver_abortFlash

  use Grid_interface,      ONLY : Grid_moveParticles, &
                                  Grid_sortParticles

  use pem_interface,       ONLY : pem_printProtonsData,  &
                                  pem_protonsBlockIDInfo

  use ProtonEmission_data, ONLY : pem_globalComm,         &
                                  pem_globalMe,           &
                                  pem_particleIndexCount, &
                                  pem_particleIndexList,  &
                                  pem_maxProtonCount,     &
                                  pem_protonCount,        &
                                  pem_protons,            &
                                  pem_protonDeterminism

#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Flash.h"
#include "ProtonEmission.h"


  logical, intent (in) :: doMove

  integer :: protonsPerBlk  (1:MAXBLOCKS,1:1)
!
!
!     ...1st step (easy): sort the protons array. All nonexistent protons get moved to
!                         the end of the array. The number of active protons (pem_protonCount)
!                         gets updated. The block ID of the protons is meaningless at
!                         this stage, since the protons have been moved through that
!                         block and are now in a different block.
!
!
  call Grid_sortParticles (pem_protons,        &
                           EMPROTON_ATTRCOUNT, &
                           pem_protonCount,    &
                           1,                  &
                           pem_maxProtonCount, &
                           protonsPerBlk,      &
                           EMPROTON_BLCK       )
!
!
!     ...2nd step (hard): determines the new block ID of the protons using their
!                         current coordinates. Since each processor is associated with
!                         a fixed set of blocks (and thus their ID's), the number of
!                         active protons (pem_protonCount) gets updated again.
!
!
  if (doMove) then

!      call pem_printProtonsData ('beforeGridMove',pem_globalMe)

      call Grid_moveParticles (pem_protons,            &
                               EMPROTON_ATTRCOUNT,     &
                               pem_maxProtonCount,     &
                               pem_protonCount,        &
                               pem_particleIndexList,  &
                               pem_particleIndexCount, &
                               pem_protonDeterminism   )

!      call pem_printProtonsData ('afterGridMove',pem_globalMe)
!      call mpi_barrier (pem_globalComm, error)
!      call Driver_abortFlash ("Stopped FLASH smoothly!")
!
!
!     ...3rd step (easy): sort the protons array again (just in case, maybe this is not
!                         needed and the 2nd step takes care of that automatically.
!
!

      if (pem_protonCount > 0) then

          call Grid_sortParticles (pem_protons,        &
                                   EMPROTON_ATTRCOUNT, &
                                   pem_protonCount,    &
                                   1,                  &
                                   pem_maxProtonCount, &
                                   protonsPerBlk,      &
                                   EMPROTON_BLCK       )
      end if

  end if
!
!
!     ...4th step (easy): extract the block info of the protons array to get ready
!                         for the block proton tracing step.
!
!
  if (pem_protonCount > 0) then
      call pem_protonsBlockIDInfo ()
  end if
!
!
!     ...Ready!
!
!
  return
end subroutine pem_updateProtons
