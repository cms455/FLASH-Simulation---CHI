!!****f* source/physics/TreeRay/TreeRay_bhAccBotNode
!!
!! NAME
!!
!!  TreeRay_bhAccBotNode
!!
!!
!! SYNOPSIS
!!
!!
!! DESCRIPTION
!!
!!
!! ARGUMENTS
!!
!!
!! RESULT
!!
!!
!!***

subroutine TreeRay_bhAccBotNode(blockno, point, blkLimits, solnData, botnode, accnode)
#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"
  integer, intent(IN) :: blockno
  integer, dimension(MDIM), intent(IN) :: point
  integer, dimension(2,MDIM), intent(IN)   :: blkLimits
  real, DIMENSION(:,:,:,:), POINTER :: solnData
  real, dimension(:), intent(IN) :: botnode
  real, dimension(:), intent(INOUT) :: accnode
  return
end subroutine TreeRay_bhAccBotNode
