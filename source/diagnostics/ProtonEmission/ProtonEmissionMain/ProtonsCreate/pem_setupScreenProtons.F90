!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonsCreate/pem_setupScreenProtons
!!
!! NAME
!!
!!  pem_setupScreenProtons
!!
!! SYNOPSIS
!!
!!  call pem_setupScreenProtons ()
!!
!! DESCRIPTION
!!
!!  Sets up the emission screen protons, which means to allocate the needed screen proton
!!  array. The screen protons are used to accumulate emission protons on the detector
!!  screen(s). The routine also sets up and commits a mpi type structure corresponding to
!!  the screen protons, which will be used when sending screen protons between processors.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine pem_setupScreenProtons ()

  use ProtonEmission_data,  ONLY : pem_maxProtonCount,      &
                                   pem_mpiScreenProtonType, &
                                   pem_screenProtons
  
  use Driver_interface,     ONLY : Driver_abortFlash

#include "Flash_mpi_implicitNone.fh"

#include "ProtonEmission.h"

  integer :: error
!
!
!     ...Allocate the screen proton array.
!
!
  allocate (pem_screenProtons (1:EMSCREEN_ATTRCOUNT,1:pem_maxProtonCount))
!
!
!     ...Create and commit the screen proton mpi type structure.
!
!
  call MPI_Type_Contiguous (EMSCREEN_ATTRCOUNT,                  &
                            FLASH_REAL,                          &
                                        pem_mpiScreenProtonType, &
                                        error                    )

  call MPI_Type_Commit (pem_mpiScreenProtonType, error)
!
!
!     ...Ready!
!
!
  return
end subroutine pem_setupScreenProtons
