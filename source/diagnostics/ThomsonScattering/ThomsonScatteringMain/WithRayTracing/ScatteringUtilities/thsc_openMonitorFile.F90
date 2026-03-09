!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_openMonitorFile
!!
!! NAME
!!
!!  thsc_openMonitorFile
!!
!! SYNOPSIS
!!
!!  call thsc_openMonitorFile ()
!!
!! DESCRIPTION
!!
!!  Opens the monitor file for recording the Thomson scattering progress. The file name
!!  has already been set during initialization.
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

subroutine thsc_openMonitorFile ()

  use ThomsonScattering_data, ONLY : thsc_currentStepNumber, &
                                     thsc_globalMe,          &
                                     thsc_monitorFileName,   &
                                     thsc_monitorFileUnit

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

      thsc_monitorFileUnit = ut_getFreeFileUnit ()

      if (firstCall) then
          open  (unit     = thsc_monitorFileUnit, &
                 file     = thsc_monitorFileName, &
                 form     = 'FORMATTED',          &
                 status   = 'UNKNOWN'             )
          firstCall = .false.
      else
          open  (unit     = thsc_monitorFileUnit, &
                 file     = thsc_monitorFileName, &
                 form     = 'FORMATTED',          &
                 status   = 'OLD',                &
                 position = 'APPEND'              )
      end if

      write (thsc_monitorFileUnit,'(/)')
      write (thsc_monitorFileUnit,'(a,i5)') ' CURRENT STEP NUMBER = ',thsc_currentStepNumber
      write (thsc_monitorFileUnit,'(/)')

  end if
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_openMonitorFile
