!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_closeEnergyProfileFile
!!
!! NAME
!!
!!  thsc_closeEnergyProfileFile
!!
!! SYNOPSIS
!!
!!  call thsc_closeEnergyProfileFile ()
!!
!! DESCRIPTION
!!
!!  Closes the energy profile file that was used during the Thomson scattering progress.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!          
!!  Only the master processor closes the file.
!!
!!***

subroutine thsc_closeEnergyProfileFile ()

  use ThomsonScattering_data, ONLY : thsc_globalMe,             &
                                     thsc_energyProfileFileUnit

  implicit none

#include "constants.h"
#include "Flash.h"
!
!
!   ...Close the file only on the master processor.
!
!
  if (thsc_globalMe == MASTER_PE) then
      close (thsc_energyProfileFileUnit)
  end if
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_closeEnergyProfileFile
