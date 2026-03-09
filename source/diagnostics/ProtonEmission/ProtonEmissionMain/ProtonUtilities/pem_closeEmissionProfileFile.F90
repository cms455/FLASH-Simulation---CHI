!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_closeEmissionProfileFile
!!
!! NAME
!!
!!  pem_closeEmissionProfileFile
!!
!! SYNOPSIS
!!
!!  call pem_closeEmissionProfileFile ()
!!
!! DESCRIPTION
!!
!!  Closes the emission profile file. Only the master processor can close this file.
!!
!! ARGUMENTS
!!
!!***

subroutine pem_closeEmissionProfileFile ()

  use ProtonEmission_data,  ONLY : pem_emissionProfileFileUnit, &
                                   pem_globalMe

  implicit none

#include "constants.h"
#include "ProtonEmission.h"
#include "Flash.h"

  logical :: fileOpen
  integer :: fileUnit
!
!
!   ...Only the master processor is allowed to close the file.
!
!
  if (pem_globalMe /= MASTER_PE) then
      return
  end if
!
!
!     ...Check the file status and close if open.
!
!
  fileUnit = pem_emissionProfileFileUnit
  inquire (unit = fileUnit, opened = fileOpen)

  if (fileOpen) then
      close (fileUnit)
  end if
!
!
!    ...Ready!
!
!
  return
end subroutine pem_closeEmissionProfileFile
