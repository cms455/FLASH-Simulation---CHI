!!****if* source/physics/Diffuse/Diffuse_getQOhm
!!
!!  NAME 
!!
!!  Diffuse_getQOhm
!!
!!  SYNOPSIS
!!
!!  Determines ohmic heating rate on a block.
!!
!!  -- stub implementation -- 
!!
!!  DESCRIPTION 
!!
!!  ARGUMENTS
!!      
!! NOTES:
!!  
!!
!!***
#include "Flash.h"
#include "constants.h"

subroutine Diffuse_getQOhm(blockId, U, Q)

  
    implicit none
    integer, INTENT(IN) :: blockId
    real, POINTER, DIMENSION(:,:,:,:), INTENT(IN) :: U
    real, DIMENSION(:,:,:), INTENT(INOUT) :: Q
    
    integer, dimension(2,MDIM):: blkLimitsGC, blkLimits
    integer, dimension(2,MDIM):: faces
    real, dimension(MDIM) :: del

  end subroutine Diffuse_getQOhm
