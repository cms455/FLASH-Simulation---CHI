!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_updatePlasma
!!
!! NAME
!!
!!  thsc_updatePlasma
!!
!! SYNOPSIS
!!
!!  call thsc_updatePlasma (integer (in) :: blockCount, 
!!                          integer (in) :: blockList (:))
!!
!! DESCRIPTION
!!
!!  Updates the physical variables of all cells on all blocks owned by the current processor
!!  after laser energy from the Thomson scattering has been deposited in the domain. This is
!!  done by calling Eos.
!!
!! ARGUMENTS
!!
!!  blockCount : number of blocks on current processor
!!  blockList  : all block ID numbers
!!
!! NOTES
!!
!!***

subroutine thsc_updatePlasma (blockCount,blockList)

  use Eos_interface,  ONLY : Eos_wrapped

  use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
                             Grid_getBlkPtr,         &
                             Grid_releaseBlkPtr

  implicit none
  
#include "constants.h"
#include "Flash.h"

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)

  integer :: block
  integer :: blockID
  integer :: ib,ie,jb,je,kb,ke

  integer :: blkLimits   (LOW:HIGH,MDIM)
  integer :: blkLimitsGC (LOW:HIGH,MDIM)

  real, pointer :: solnData (:,:,:,:)
!
!
!    ...loop over all blocks in current processor.
!
!
  do block = 1, blockCount

     blockID = blockList (block)

     call Grid_getBlkPtr         (blockID, solnData, CENTER)
     call Grid_getBlkIndexLimits (blockID, blkLimits, blkLimitsGC, CENTER)

     ib = blkLimits (LOW ,IAXIS)
     ie = blkLimits (HIGH,IAXIS)
     jb = blkLimits (LOW ,JAXIS)
     je = blkLimits (HIGH,JAXIS)
     kb = blkLimits (LOW ,KAXIS)
     ke = blkLimits (HIGH,KAXIS)

     solnData (EELE_VAR,ib:ie,jb:je,kb:ke) = solnData (EELE_VAR,ib:ie,jb:je,kb:ke) &
                                           + solnData (DEPO_VAR,ib:ie,jb:je,kb:ke)

     call Grid_releaseBlkPtr (blockID, solnData, CENTER)

     call Eos_wrapped  (MODE_DENS_EI_GATHER, blkLimits, blockID)

  enddo
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_updatePlasma
