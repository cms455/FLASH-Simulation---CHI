!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonsCreate/pem_createProtons3DRec
!!
!! NAME
!!
!!  pem_createProtons3DRec
!!
!! SYNOPSIS
!!
!!  call pem_createProtons3DRec (integer, intent (in)    :: blockCount,
!!                               integer, intent (in)    :: blockList (:),
!!                               real,    intent (in)    :: timeStep,
!!                               logical, intent (in)    :: countOnly,
!!                               logical, intent (inout) :: emissionInitiate,
!!                               logical, intent (inout) :: emissionIncomplete)
!!
!! DESCRIPTION
!!
!!  Generates emission protons inside the cells of each 3D cartesian block on the current processor.
!!  The location of the protons is at the corresponding cell centers with their velocity arrows
!!  pointing radially outward.
!!
!! ARGUMENTS
!!
!!  blockCount         : Number of blocks on current processor
!!  blockList          : All block ID numbers
!!  timeStep           : The current time step duration
!!  countOnly          : Should the protons only be counted and not created?
!!  emissionInitiate   : Is true, if the emission process starts
!!  emissionIncomplete : If true, the emission process is not done yet
!!
!! NOTES
!!
!!***

subroutine pem_createProtons3DRec (blockCount,                  &
                                   blockList,                   &
                                   timeStep,                    &
                                   countOnly,                   &
                                              emissionInitiate, &
                                              emissionIncomplete)

  use Driver_interface,     ONLY : Driver_abortFlash
 
  use Grid_interface,       ONLY : Grid_getBlkBC,          &
                                   Grid_getBlkBoundBox,    &
                                   Grid_getBlkIndexLimits, &
                                   Grid_getBlkPtr,         &
                                   Grid_getCellCoords,     &
                                   Grid_getDeltas,         &
                                   Grid_releaseBlkPtr

  use pem_interface,        ONLY : pem_createBlockProtons3DRec
 
  use ProtonEmission_data,  ONLY : pem_cellCentersX, &
                                   pem_cellCentersY, &
                                   pem_cellCentersZ, &
                                   pem_protonCount
  
  implicit none

#include "ProtonEmission.h"
#include "constants.h"

  integer, intent (in)    :: blockCount
  integer, intent (in)    :: blockList (1:blockCount)
  real,    intent (in)    :: timeStep
  logical, intent (in)    :: countOnly
  logical, intent (inout) :: emissionInitiate
  logical, intent (inout) :: emissionIncomplete

  logical :: includeGuardCells

  integer :: block, blockID
  integer :: iDimBlock, jDimBlock, kDimBlock
  integer :: imaxBlock, jmaxBlock, kmaxBlock
  integer :: iminBlock, jminBlock, kminBlock

  logical, save :: blockIncomplete     ! retain info for next call to subroutine
  integer, save :: blockStart          ! retain info for next call to subroutine

  real    :: cellVolume
  real    :: xminBlock, yminBlock, zminBlock
  real    :: xmaxBlock, ymaxBlock, zmaxBlock

  real    :: delta (1:MDIM)

  integer :: blkLimits   (LOW:HIGH,1:MDIM)
  integer :: blkLimitsGC (LOW:HIGH,1:MDIM)
  integer :: faces       (LOW:HIGH,1:MDIM)
  real    :: bndBox      (LOW:HIGH,1:MDIM)

  real, pointer :: solnData (:,:,:,:)
!
!
!     ...Loop over all blocks in current processor.
!
!
  if (emissionInitiate) then
      blockStart = 1
      blockIncomplete = .false.
      emissionInitiate = .false.
  end if

  do block = blockStart, blockCount

     blockID = blockList (block)

     if (blockID < 1) then
         write (*,*) ' block = ',block
         call Driver_abortFlash ("pem_createProtons3DRec: block ID < 1 encountered! ")
     end if

     call Grid_getDeltas         (blockID, delta)
     call Grid_getBlkBC          (blockID, faces)
     call Grid_getBlkBoundBox    (blockID, bndBox)
     call Grid_getBlkPtr         (blockID, solnData, CENTER)
     call Grid_getBlkIndexLimits (blockID, blkLimits, blkLimitsGC, CENTER)

     cellVolume = delta (IAXIS) * delta (JAXIS) * delta (KAXIS)

     xminBlock = bndBox (LOW ,IAXIS)
     xmaxBlock = bndBox (HIGH,IAXIS)
     yminBlock = bndBox (LOW ,JAXIS)
     ymaxBlock = bndBox (HIGH,JAXIS)
     zminBlock = bndBox (LOW ,KAXIS)
     zmaxBlock = bndBox (HIGH,KAXIS)

     iminBlock = blkLimits (LOW ,IAXIS)
     imaxBlock = blkLimits (HIGH,IAXIS)
     jminBlock = blkLimits (LOW ,JAXIS)
     jmaxBlock = blkLimits (HIGH,JAXIS)
     kminBlock = blkLimits (LOW ,KAXIS)
     kmaxBlock = blkLimits (HIGH,KAXIS)

     iDimBlock = imaxBlock - iminBlock + 1
     jDimBlock = jmaxBlock - jminBlock + 1
     kDimBlock = kmaxBlock - kminBlock + 1

     allocate (pem_cellCentersX (iminBlock:imaxBlock))
     allocate (pem_cellCentersY (jminBlock:jmaxBlock))
     allocate (pem_cellCentersZ (kminBlock:kmaxBlock))

     includeGuardCells = .false.

     call Grid_getCellCoords (IAXIS, blockID, CENTER,  includeGuardCells, pem_cellCentersX (:), iDimBlock)
     call Grid_getCellCoords (JAXIS, blockID, CENTER,  includeGuardCells, pem_cellCentersY (:), jDimBlock)
     call Grid_getCellCoords (KAXIS, blockID, CENTER,  includeGuardCells, pem_cellCentersZ (:), kDimBlock)

     call pem_createBlockProtons3DRec (blockID,                         &
                                       iminBlock, imaxBlock,            &
                                       jminBlock, jmaxBlock,            &
                                       kminBlock, kmaxBlock,            &
                                       timeStep,                        &
                                       cellVolume,                      &
                                       countOnly,                       &
                                       solnData (:,:,:,:),              &
                                       blockIncomplete                  )
!
!
!     ...Consider next block.
!
!
     deallocate (pem_cellCentersX)
     deallocate (pem_cellCentersY)
     deallocate (pem_cellCentersZ)

     call Grid_releaseBlkPtr (blockID, solnData, CENTER)

     if (blockIncomplete) then            ! all protons of the current block could
         blockStart = block               ! not be emitted due to memory constraint
         emissionIncomplete = .true.      ! in the emission proton array.
         return                           ! Save the current block number, process
     end if                               ! all emitted protons and call routine again.

  end do

  emissionIncomplete = .false.
!
!
!     ...Ready!
!
!
  return
end subroutine pem_createProtons3DRec
