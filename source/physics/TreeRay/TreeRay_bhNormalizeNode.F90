!!****f* source/physics/TreeRay/TreeRay_bhNormalizeNode
!!
!! NAME
!!
!!  TreeRay_bhNormalizeNode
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

subroutine TreeRay_bhNormalizeNode(smr, node)
#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"
  real, dimension(MDIM), intent(IN) :: smr
  real, dimension(:), intent(INOUT) :: node

  return
end subroutine TreeRay_bhNormalizeNode

