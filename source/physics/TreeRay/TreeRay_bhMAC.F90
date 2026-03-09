!!****f* source/physics/TreeRay/TreeRay_bhMAC
!!
!! NAME
!!
!!  TreeRay_bhMAC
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

logical function TreeRay_bhMAC(node, ndSize2, dr, blockno, point, blkLimits, solnData)
#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"
  real, dimension(:), intent(IN) :: node
  real, intent(IN) :: ndSize2
  integer, dimension(MDIM), intent(IN) :: point
  real, dimension(MDIM+2), intent(IN) :: dr
  integer, intent(IN) :: blockno
  integer, dimension(2,MDIM), intent(IN)   :: blkLimits
  real, DIMENSION(:,:,:,:), POINTER :: solnData

  TreeRay_bhMAC = .true.
  return
end function TreeRay_bhMAC


