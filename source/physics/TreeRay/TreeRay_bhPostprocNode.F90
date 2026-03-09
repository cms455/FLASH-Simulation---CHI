!!****f* source/physics/TreeRay/TreeRay_bhPostprocNode
!!
!! NAME
!!
!!  TreeRay_bhPostprocNode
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

subroutine TreeRay_bhPostprocNode(ndSize, node)
#include "Flash_mpi_implicitNone.fh"
#include "constants.h"
#include "Flash.h"
  real, intent(IN) :: ndSize
  real, dimension(:), intent(INOUT)  :: node

  return
end subroutine TreeRay_bhPostprocNode

