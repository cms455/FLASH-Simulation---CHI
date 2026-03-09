!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonsCreate/pem_setupProtons
!!
!! NAME
!!
!!  pem_setupProtons
!!
!! SYNOPSIS
!!
!!  call pem_setupProtons ()
!!
!! DESCRIPTION
!!
!!  Sets up the emission protons, which means to allocate the needed proton array. The proton
!!  array is used to track the protons through the domain.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine pem_setupProtons ()

  use ProtonEmission_data, ONLY : pem_maxProtonCount, &
                                  pem_protons

  implicit none

#include "ProtonEmission.h"
!
!
!     ...Allocate the emission proton array.
!
!
  allocate (pem_protons (1:EMPROTON_ATTRCOUNT,1:pem_maxProtonCount))
!
!
!     ...Ready!
!
!
  return
end subroutine pem_setupProtons
