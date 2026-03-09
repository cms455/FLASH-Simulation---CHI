!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_closeMonitorFile
!!
!! NAME
!!
!!  thsc_closeMonitorFile
!!
!! SYNOPSIS
!!
!!  call thsc_closeMonitorFile ()
!!
!! DESCRIPTION
!!
!!  Closes the monitor file for recording the Thomson scattering progress.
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

subroutine thsc_closeMonitorFile ()

  use ThomsonScattering_data, ONLY : thsc_globalMe,       &
                                     thsc_monitorFileUnit

  implicit none

#include "constants.h"
#include "Flash.h"
!
!
!   ...Close the file only on the master processor.
!
!
  if (thsc_globalMe == MASTER_PE) then
      close (thsc_monitorFileUnit)
  end if
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_closeMonitorFile
