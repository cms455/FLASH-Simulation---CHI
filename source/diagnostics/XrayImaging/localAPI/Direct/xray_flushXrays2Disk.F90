!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_flushXrays2Disk
!!
!! NAME
!!
!!  xray_flushXrays2Disk
!!
!! SYNOPSIS
!!
!!  call xray_flushXrays2Disk ()
!!
!! DESCRIPTION
!!
!!  This routine is responsible for recording the current batch of X-rays on the corresponding
!!  detector files. The following steps are performed:
!!
!!     1) Sum all X-ray exponential attenuation sums over all processors.
!!     2) On the master processor, assemble each detector screen bucket of X-rays.
!!     3) On the master processor, write each bucket to the corresponding detector file.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!  The routine has been designed in such a way that it can be called multiple times
!!  during a X-ray imaging simulation. The detector X-rays written out will be simply
!!  appended to the existing printout detector files.
!!
!!***

subroutine xray_flushXrays2Disk ()

  implicit none

  return
end subroutine xray_flushXrays2Disk
