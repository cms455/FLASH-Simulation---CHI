!!****if* source/diagnostics/XrayImaging/localAPI/xray_createXrayTags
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

  implicit none

  return
end subroutine xray_createXrayTags
