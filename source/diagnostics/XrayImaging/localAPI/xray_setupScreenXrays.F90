!!****if* source/diagnostics/XrayImaging/localAPI/xray_setupScreenXrays
!!
!! NAME
!!
!!  xray_setupScreenXrays
!!
!! SYNOPSIS
!!
!!  call xray_setupScreenXrays ()
!!
!! DESCRIPTION
!!
!!  Sets up the screen X-rays, which means to allocate the needed screen X-ray array.
!!  The screen X-rays are used to accumulate X-rays on the detector screen(s).
!!  The routine also sets up and commits a mpi type structure corresponding to the
!!  screen X-rays, which will be used when sending screen X-rays between processors.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine xray_setupScreenXrays ()

  implicit none

  return
end subroutine xray_setupScreenXrays
