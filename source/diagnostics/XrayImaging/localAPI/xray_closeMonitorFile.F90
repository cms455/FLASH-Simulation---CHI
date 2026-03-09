!!****if* source/diagnostics/XrayImaging/localAPI/xray_closeMonitorFile
!!
!! NAME
!!
!!  xray_closeMonitorFile
!!
!! SYNOPSIS
!!
!!  call xray_closeMonitorFile ()
!!
!! DESCRIPTION
!!
!!  Closes the monitor file for recording X-ray imaging progress.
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

subroutine xray_closeMonitorFile ()

  implicit none

  return
end subroutine xray_closeMonitorFile
