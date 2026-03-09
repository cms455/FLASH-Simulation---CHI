!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayUtilities/xray_openMonitorFile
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

  use XrayImaging_data, ONLY : xray_globalMe,        &
                               xray_monitorFileName, &
                               xray_monitorFileUnit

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
  if (xray_globalMe == MASTER_PE) then

      xray_monitorFileUnit = ut_getFreeFileUnit ()

      if (firstCall) then
          open  (unit   = xray_monitorFileUnit, &
                 file   = xray_monitorFileName, &
                 form   = 'FORMATTED',          &
                 status = 'UNKNOWN'             )
          firstCall = .false.
      else
          open  (unit     = xray_monitorFileUnit, &
                 file     = xray_monitorFileName, &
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
end subroutine xray_openMonitorFile
