!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_closeMonitorFile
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

  implicit none

  return
end subroutine thsc_closeMonitorFile
