!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_openMonitorFile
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

  implicit none

  return
end subroutine thsc_openMonitorFile
