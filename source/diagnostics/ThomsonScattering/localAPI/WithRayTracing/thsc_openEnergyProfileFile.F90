!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_openEnergyProfileFile
!!
!! NAME
!!
!!  thsc_openEnergyProfileFile
!!
!! SYNOPSIS
!!
!!  call thsc_openEnergyProfileFile ()
!!
!! DESCRIPTION
!!
!!  Opens the energy profile file for recording laser energy in/out of the domain during the Thomson
!!  scattering progress. The file name has already been set during initialization.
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

subroutine thsc_openEnergyProfileFile ()

  implicit none

  return
end subroutine thsc_openEnergyProfileFile
