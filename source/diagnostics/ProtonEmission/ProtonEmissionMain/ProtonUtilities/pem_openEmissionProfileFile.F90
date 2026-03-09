!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_openEmissionProfileFile
!!
!! NAME
!!
!!  pem_openEmissionProfileFile
!!
!! SYNOPSIS
!!
!!  call pem_openEmissionProfileFile ()
!!
!! DESCRIPTION
!!
!!  Opens the emission profile file for recording emission statistics. The file unit
!!  and its name have already been determined during initialization.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!          
!!  none
!!
!!***

subroutine pem_openEmissionProfileFile ()

  use Driver_interface,    ONLY : Driver_abortFlash

  use ProtonEmission_data, ONLY : pem_globalMe,                &
                                  pem_initEmissionProfileFile, &
                                  pem_emissionProfileFileName, &
                                  pem_emissionProfileFileUnit

  implicit none

#include "constants.h"
#include "ProtonEmission.h"
#include "Flash.h"

  character (len = MAX_STRING_LENGTH) :: fileName

  integer :: fileUnit
  integer :: ut_getFreeFileUnit
!
!
!   ...Open the file only on the master processor.
!
!
  if (pem_globalMe /= MASTER_PE) then
      return
  end if

  fileUnit = ut_getFreeFileUnit ()
  fileName = pem_emissionProfileFileName

  if (pem_initEmissionProfileFile) then
      open  (fileUnit, file = fileName, status = 'UNKNOWN')
      write (fileUnit,'(9a)') "# Step"                     , &
                              "    Time (s)"               , &
                              "      dt (s)"               , &
                              "     Emitted"               , &
                              "       Total Emitted"       , &
                              "            Recorded"       , &
                              "   Detector"
      write (fileUnit,'(a)')  "#"
      pem_initEmissionProfileFile = .false.
  else
      open  (fileUnit, file = fileName, status = 'OLD', position = 'APPEND')
  end if

  pem_emissionProfileFileUnit = fileUnit
!
!
!    ...Ready!
!
!
  return
end subroutine pem_openEmissionProfileFile
