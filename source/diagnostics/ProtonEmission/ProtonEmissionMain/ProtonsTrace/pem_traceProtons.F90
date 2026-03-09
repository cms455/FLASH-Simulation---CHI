!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonsTrace/pem_traceProtons
!!
!! NAME
!!
!!  pem_traceProtons
!!
!! SYNOPSIS
!!
!!  call pem_traceProtons ()
!!
!! DESCRIPTION
!!
!!  Follows the collection of all protons at this stage through one block. This routine calls
!!  the appropriate subroutines according to the domain grid geometry specified.
!!
!! ARGUMENTS
!!
!!***

subroutine pem_traceProtons () 

  use Driver_interface,     ONLY : Driver_abortFlash

  use pem_interface,        ONLY : pem_traceProtons3DRec

  use ProtonEmission_data,  ONLY : pem_gridGeometry,           &
                                   pem_protonCount,            &
                                   pem_protonsOnBlockBoundary

  implicit none

#include "ProtonEmission.h"
!
!
!     ...Select the appropriate subroutine.
!
!
  if (pem_protonCount > 0) then

      select case (pem_gridGeometry)

      case (GRID_3DCARTESIAN)
        call pem_traceProtons3DRec ()
      case default
        call Driver_abortFlash ('[pem_traceProtons] ERROR: unsupported/unknown geometry')

      end select

  end if
!
!
!     ...After at least one call to the proton tracing routine, all protons will
!        be located on a block boundary.
!
!
  pem_protonsOnBlockBoundary = .true.
!
!
!    ...Ready!
!
!
  return
end subroutine pem_traceProtons
