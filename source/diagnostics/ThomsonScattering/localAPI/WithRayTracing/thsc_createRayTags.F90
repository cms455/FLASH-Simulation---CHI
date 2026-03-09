!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_createRayTags
!!
!! NAME
!!
!!  thsc_createRayTags
!!
!! SYNOPSIS
!!
!!  call thsc_createRayTags ()
!!
!! DESCRIPTION
!!
!!  Creates a unique global tag number for each ray. This is achieved by
!!  performing the following three steps:
!!
!!     1) Block unique tag assignment --> Assign consecutive tag values
!!        starting from 1 in each block. After this step, the tags of the
!!        rays in each LEAF block will have duplicate values.
!!
!!     2) Processor unique tag assignment --> Assign consecutive tag values
!!        starting from 1 for all rays on the current processor. After this
!!        step, the tags are unique at processor level but duplicated among
!!        processors. This step is done by looping over all blocks on the
!!        processor adding up all number of rays on the blocks lower than
!!        the block being analyzed.
!!
!!     3) Global unique tag assignment --> Assign consecutive tag values
!!        starting from 1 for all rays present on all processors at this
!!        moment. Using MPI_Allgather, the same is done as for step 2) but
!!        at processor level, i.e adding up all number of rays on the
!!        processors lower than the processor being analyzed.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!  Since the tags consist of consecutive integers, this method of tag
!!  generation will work for N rays in a simulation, where N is the maximum
!!  integer representable on the machine.
!!
!!***

subroutine thsc_createRayTags ()

  implicit none

  return
end subroutine thsc_createRayTags
