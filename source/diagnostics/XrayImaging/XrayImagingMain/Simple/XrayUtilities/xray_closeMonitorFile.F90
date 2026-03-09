!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayUtilities/xray_closeMonitorFile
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

  use XrayImaging_data, ONLY : xray_globalMe,       &
                               xray_monitorFileUnit

  implicit none

#include "constants.h"
#include "Flash.h"
!
!
!   ...Close the file only on the master processor.
!
!
  if (xray_globalMe == MASTER_PE) then
      close (xray_monitorFileUnit)
  end if
!
!
!    ...Ready!
!
!
  return
end subroutine xray_closeMonitorFile
