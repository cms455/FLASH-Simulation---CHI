!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XraysCreate/xray_createXrayTags
!!
!! NAME
!!
!!  xray_createXrayTags
!!
!! SYNOPSIS
!!
!!  call xray_createXrayTags ()
!!
!! DESCRIPTION
!!
!!  Creates a unique global tag number for each X-ray created during the entire
!!  time step cycle. This is achieved by performing the following four steps:
!!
!!     1) Block unique tag assignment --> Assign consecutive tag values
!!        starting from 1 in each block. After this step, the tags of the
!!        X-rays in each LEAF block will have duplicate values.
!!
!!     2) Processor unique tag assignment --> Assign consecutive tag values
!!        starting from 1 for all X-rays on the current processor. After this
!!        step, the tags are unique at processor level but duplicated among
!!        processors. This step is done by looping over all blocks on the
!!        processor adding up all number of X-rays on the blocks lower than
!!        the block being analyzed.
!!
!!     3) Batch global unique tag assignment --> Assign consecutive tag values
!!        starting from 1 for all X-rays present on all processors for the
!!        current batch. Using MPI_Allgather, the same is done as for step 2)
!!        but at processor level, i.e. adding up all number of X-rays on the
!!        processors lower than the processor being analyzed.
!!
!!     4) Overall global unique tag adjustment --> Adjust consecutive tag values
!!        such that all X-rays created during the entire time step will have
!!        a unique tag. This is simply done by adding the value of the previous
!!        maximum tag value. After this step has been done, the maximum tag value is
!!        updated by the number of X-rays generated for the current batch on
!!        all processors.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!  Since the tags consist of consecutive integers, this method of tag
!!  generation will work for N X-rays in a simulation, where N is the
!!  maximum integer representable on the machine.
!!
!!***

subroutine xray_createXrayTags ()

  use XrayImaging_data,  ONLY : xray_globalComm,             &
                                xray_globalMe,               &
                                xray_globalNumProcs,         &
                                xray_maxXrayCount,           &
                                xray_tagMax,                 &
                                xray_XrayCount,              &
                                xray_Xrays
  
  use Driver_interface,    ONLY : Driver_abortFlash
  use Grid_interface,      ONLY : Grid_getLocalNumBlks

#include "Flash_mpi_implicitNone.fh"

#include "Flash.h"
#include "constants.h"
#include "XrayImaging.h"


  integer :: block
  integer :: blockID
  integer :: error
  integer :: localNumBlocks
  integer :: myBlockTagOffset
  integer :: myProcBlockTagOffset
  integer :: myProcTagOffset
  integer :: proc
  integer :: xray

  integer, allocatable :: localNumXrays (:)     ! Number of X-rays on each process
  integer, allocatable :: myBlockXrays  (:)     ! Number of X-rays on each block
!
!
!     ...Get the number of blocks on the current processor and allocate the
!        necessary arrays.
!
!
  call Grid_getLocalNumBlks (localNumBlocks)

  allocate (myBlockXrays  (0:localNumBlocks ))
  allocate (localNumXrays (1:xray_globalNumProcs))
!
!
!     ...Step 1: Assign each X-ray a unique contiguous tag on this process.
!
!
  myBlockXrays (0:localNumBlocks) = 0

  do xray = 1, xray_XrayCount
     blockID = int (xray_Xrays (XRAY_BLCK,xray))
     myBlockXrays (blockID) = myBlockXrays (blockID) + 1
     xray_Xrays (XRAY_TAGS,xray) = real (myBlockXrays (blockID))
  end do
!
!
!     ...Step 2: Calculate array that will determine block offsets for each block.
!
!  
  do block = 2,localNumBlocks
     myBlockXrays (block) = myBlockXrays (block) + myBlockXrays (block - 1)
  end do
!
!
!     ...Step 3: Calculate processor offset for current processor.
!
!
  call MPI_Allgather (xray_XrayCount,  &       ! this is being sent from i-th process
                      1,               &       ! how many elements ?
                      MPI_INTEGER,     &       ! type of elements sent
                      localNumXrays,   &       ! stored into i-th array element on all processes
                      1,               &       ! number of elements stored
                      MPI_INTEGER,     &       ! type of elements stored
                      xray_globalComm, &       ! communicator handle
                      error            )       ! error handle

  myProcTagOffset = 0

  do proc = 1, xray_globalMe
     myProcTagOffset = myProcTagOffset + localNumXrays (proc)
  end do
!
!
!     ...Combine steps 1,2,3 and 4 to calculate the time step globally unique tag. 
!
!
  do xray = 1, xray_XrayCount

     blockID = int (xray_Xrays (XRAY_BLCK,xray))

     myBlockTagOffset     = myBlockXrays (blockID - 1)
     myProcBlockTagOffset = myProcTagOffset + myBlockTagOffset

     xray_Xrays (XRAY_TAGS,xray) = xray_Xrays (XRAY_TAGS,xray) + real (xray_tagMax + myProcBlockTagOffset)

  end do
!
!
!     ...For next batch step 4: Update the maximum tag value by the number of X-rays
!        generated during the current batch.
!
!
  xray_tagMax = xray_tagMax + sum (localNumXrays (1:xray_globalNumProcs))
!
!
!     ...Deallocate arrays used. 
!
!
  deallocate (myBlockXrays )
  deallocate (localNumXrays)
!
!
!     ...Ready! 
!
!
  return
end subroutine xray_createXrayTags
