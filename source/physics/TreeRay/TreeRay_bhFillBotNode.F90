!!****f* source/physics/TreeRay/TreeRay_bhFillBotNode
!!
!! NAME
!!
!!  TreeRay_bhFillBotNode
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

subroutine TreeRay_bhFillBotNode(blockno, point, solnData, botnode)
#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"
  integer, intent(IN) :: blockno
  integer, dimension(MDIM), intent(IN) :: point
  real, DIMENSION(:,:,:,:), POINTER :: solnData
  real, dimension(:), intent(INOUT) :: botnode
  return
end subroutine TreeRay_bhFillBotNode
