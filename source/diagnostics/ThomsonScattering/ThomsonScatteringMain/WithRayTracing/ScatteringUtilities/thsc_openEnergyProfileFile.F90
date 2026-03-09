!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_openEnergyProfileFile
!!
!! NAME
!!
!!  thsc_openEnergyProfileFile
!!
!! SYNOPSIS
!!
!!  call thsc_openEnergyProfileFile ()
!!
!! DESCRIPTION
!!
!!  Opens the energy profile file for recording laser energy in/out of the domain during the Thomson
!!  scattering progress. The file name has already been set during initialization.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!          
!!  Only the master processor opens the file.
!!
!!***

subroutine thsc_openEnergyProfileFile ()

  use ThomsonScattering_data, ONLY : thsc_globalMe,              &
                                     thsc_energyProfileFileName, &
                                     thsc_energyProfileFileUnit

  implicit none

#include "constants.h"
#include "Flash.h"

  logical, save :: firstCall = .true.

  integer :: ut_getFreeFileUnit
!
!
!   ...Open the file only on the master processor.
!
!
  if (thsc_globalMe == MASTER_PE) then

      thsc_energyProfileFileUnit = ut_getFreeFileUnit ()

      if (firstCall) then
          open  (unit     = thsc_energyProfileFileUnit, &
                 file     = thsc_energyProfileFileName, &
                 form     = 'FORMATTED',          &
                 status   = 'UNKNOWN'             )
          firstCall = .false.
      else
          open  (unit     = thsc_energyProfileFileUnit, &
                 file     = thsc_energyProfileFileName, &
                 form     = 'FORMATTED',          &
                 status   = 'OLD',                &
                 position = 'APPEND'              )
      end if

  end if
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_openEnergyProfileFile
