!!****if* source/diagnostics/XrayImaging/localAPI/xray_detectorsCheck2DCyl3D
!!
!! NAME
!!
!!  xray_detectorsCheck2DCyl3D
!!
!! SYNOPSIS
!!
!!  call xray_detectorsCheck2DCyl3D ()
!!
!! DESCRIPTION
!!
!!  Checks the collected detectors data with respect to 2D cylindrical domains, which are
!!  implicitly 3D cylindrical domains. All checks which depend specifically on 2D cylindrical
!!  domain grid details should go in here. Currently it contains the following:
!!
!!         1) Check, if all detector screen areas are completely outside of the implicit
!!            3D cylindrical domain volume.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

subroutine xray_detectorsCheck2DCyl3D ()

  implicit none

  return
end subroutine xray_detectorsCheck2DCyl3D
