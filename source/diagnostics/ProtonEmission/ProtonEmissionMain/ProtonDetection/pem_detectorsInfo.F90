!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonDetection/pem_detectorsInfo
!!
!! NAME
!!
!!  pem_detectorsInfo
!!
!! SYNOPSIS
!!
!!  call pem_detectorsInfo ()
!!
!! DESCRIPTION
!!
!!  Generates information about the proton detectors for specific grid geometries. In here
!!  all detector information is generated that can be generated at initialization. This routine
!!  calls the appropriate subroutines according to the domain geometry specified. If the
!!  geometry does not figure inside this routine it simply does nothing and exits.
!!
!! ARGUMENTS
!!
!!***

subroutine pem_detectorsInfo ()

  use pem_interface,        ONLY : pem_detectorsInfo3DRec
  use ProtonEmission_data,  ONLY : pem_gridGeometry

  implicit none

#include "ProtonEmission.h"
!
!
!     ...Select the appropriate subroutine.
!
!
  select case (pem_gridGeometry)

    case (GRID_3DCARTESIAN)
      call pem_detectorsInfo3DRec ()
    case default
      return

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine pem_detectorsInfo
