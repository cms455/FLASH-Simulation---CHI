!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonsCreate/pem_createProtonTags
!!
!! NAME
!!
!!  pem_createProtonTags
!!
!! SYNOPSIS
!!
!!  call pem_createProtonTags ()
!!
!! DESCRIPTION
!!
!!  Creates a unique global tag number for each emission proton. This is achieved by
!!  performing the following three steps:
!!
!!     1) Block unique tag assignment --> Assign consecutive tag values
!!        starting from 1 in each block. After this step, the tags of the
!!        protons in each LEAF block will have duplicate values.
!!
!!     2) Processor unique tag assignment --> Assign consecutive tag values
!!        starting from 1 for all protons on the current processor. After this
!!        step, the tags are unique at processor level but duplicated among
!!        processors. This step is done by looping over all blocks on the
!!        processor adding up all number of protons on the blocks lower than
!!        the block being analyzed.
!!
!!     3) Global unique tag assignment --> Assign consecutive tag values
!!        starting from 1 for all protons present on all processors at this
!!        moment. Using MPI_Allgather, the same is done as for step 2) but
!!        at processor level, i.e. adding up all number of protons on the
!!        processors lower than the processor being analyzed.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!  Since the tags consist of consecutive integers, this method of tag
!!  generation will work for N protons in a simulation, where N is the
!!  maximum integer representable on the machine.
!!
!!  All processors need to call this routine due to calling of collective
!!  MPI procedures.
!!
!!***

subroutine pem_createProtonTags ()

  use ProtonEmission_data,  ONLY : pem_globalComm,     &
                                   pem_globalMe,       &
                                   pem_globalNumProcs, &
                                   pem_maxProtonCount, &
                                   pem_protonCount,    &
                                   pem_protons,        &
                                   pem_tagStart
  
  use Driver_interface,     ONLY : Driver_abortFlash
  use Grid_interface,       ONLY : Grid_getLocalNumBlks

#include "Flash_mpi_implicitNone.fh"

#include "Flash.h"
#include "constants.h"
#include "ProtonEmission.h"


  integer :: block
  integer :: blockID
  integer :: error
  integer :: localNumBlocks
  integer :: myBlockTagOffset
  integer :: myProcBlockTagOffset
  integer :: myProcTagOffset
  integer :: proc
  integer :: proton

  integer, allocatable :: localNumProtons (:)     ! Number of protons on each process
  integer, allocatable :: myBlockProtons  (:)     ! Number of protons on each block
!
!
!     ...Get the number of blocks on the current processor and allocate the
!        necessary arrays.
!
!
  call Grid_getLocalNumBlks (localNumBlocks)

  allocate (myBlockProtons  (0:localNumBlocks ))
  allocate (localNumProtons (1:pem_globalNumProcs))
!
!
!     ...Step 1: Assign each proton a unique contiguous tag on this process.
!
!
  myBlockProtons (0:localNumBlocks) = 0

  do proton = 1, pem_protonCount
     blockID = int (pem_protons (EMPROTON_BLCK,proton))
     myBlockProtons (blockID) = myBlockProtons (blockID) + 1
     pem_protons (EMPROTON_TAGS,proton) = real (myBlockProtons (blockID))
  end do
!
!
!     ...Step 2: Calculate array that will determine block offsets for each block.
!
!  
  do block = 2,localNumBlocks
     myBlockProtons (block) = myBlockProtons (block) + myBlockProtons (block - 1)
  end do
!
!
!     ...Step 3: Calculate processor offset for current processor.
!
!
  call MPI_Allgather (pem_protonCount, &       ! this is being sent from i-th process
                      1,               &       ! how many elements ?
                      MPI_INTEGER,     &       ! type of elements sent
                      localNumProtons, &       ! stored into i-th array element on all processes
                      1,               &       ! number of elements stored
                      MPI_INTEGER,     &       ! type of elements stored
                      pem_globalComm,  &       ! communicator handle
                      error            )       ! error handle

  myProcTagOffset = 0

  do proc = 1, pem_globalMe
     myProcTagOffset = myProcTagOffset + localNumProtons (proc)
  end do
!
!
!     ...Combine steps 1,2 and 3 to calculate the globally unique tag. 
!
!
  do proton = 1, pem_protonCount

     blockID = int (pem_protons (EMPROTON_BLCK,proton))

     myBlockTagOffset     = myBlockProtons (blockID - 1)
     myProcBlockTagOffset = myProcTagOffset + myBlockTagOffset

     pem_protons (EMPROTON_TAGS,proton) = pem_protons (EMPROTON_TAGS,proton) &
                                          + real (pem_tagStart + myProcBlockTagOffset)
  end do
!
!
!     ...Deallocate arrays used. 
!
!
  deallocate (myBlockProtons )
  deallocate (localNumProtons)
!
!
!     ...Ready! 
!
!
  return
end subroutine pem_createProtonTags
