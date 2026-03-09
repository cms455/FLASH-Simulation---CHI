!!****if* source/diagnostics/ThomsonScattering/localAPI/NoRayTracing/thsc_closeDetectorFiles
!!
!! NAME
!!
!!  thsc_closeDetectorFiles
!!
!! SYNOPSIS
!!
!!  call thsc_closeDetectorFiles ()
!!
!! DESCRIPTION
!!
!!  Closes all detector files that are currently open. Only the master processor can close
!!  detector files.
!!
!! ARGUMENTS
!!  none
!!***

subroutine thsc_closeDetectorFiles ()

  implicit none

  return
end subroutine thsc_closeDetectorFiles
