!!****f* source/physics/TreeRay/TreeRay_bhNodeContrib
!!
!! NAME
!!
!!  TreeRay_bhNodeContrib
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

subroutine TreeRay_bhNodeContrib(node, ndSize, dr, blockno, point, blkLimits, solnData)
#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"
  real, dimension(:), intent(IN) :: node
  real, intent(IN) :: ndSize  
  integer, intent(IN) :: blockno
  integer, dimension(MDIM), intent(IN) :: point
  real, dimension(MDIM+2), intent(IN) :: dr
  integer, dimension(2,MDIM), intent(IN)   :: blkLimits
  real, DIMENSION(:,:,:,:), POINTER :: solnData

  return
end subroutine TreeRay_bhNodeContrib
