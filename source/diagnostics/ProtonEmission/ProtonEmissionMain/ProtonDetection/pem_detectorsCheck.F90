!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonDetection/pem_detectorsCheck
!!
!! NAME
!!
!!  pem_detectorsCheck
!!
!! SYNOPSIS
!!
!!  call pem_detectorsCheck ()
!!
!! DESCRIPTION
!!
!!  Checks the collected detectors data for specific grid geometries. This routine calls the
!!  appropriate subroutines according to the domain geometry specified. If the geometry does not
!!  figure inside this routine it simply does nothing and exits.
!!
!! ARGUMENTS
!!
!!***

subroutine pem_detectorsCheck ()

  use pem_interface,        ONLY : pem_detectorsCheck3DRec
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
      call pem_detectorsCheck3DRec ()
    case default
      return

  end select
!
!
!    ...Ready!
!
!
  return
end subroutine pem_detectorsCheck
