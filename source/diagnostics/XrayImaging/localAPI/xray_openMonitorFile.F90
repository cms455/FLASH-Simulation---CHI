!!****if* source/diagnostics/XrayImaging/localAPI/xray_openMonitorFile
!!
!! NAME
!!
!!  xray_openMonitorFile
!!
!! SYNOPSIS
!!
!!  call xray_openMonitorFile ()
!!
!! DESCRIPTION
!!
!!  Opens the monitor file for recording X-ray imaging progress. The file name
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

subroutine xray_openMonitorFile ()

  implicit none

  return
end subroutine xray_openMonitorFile
