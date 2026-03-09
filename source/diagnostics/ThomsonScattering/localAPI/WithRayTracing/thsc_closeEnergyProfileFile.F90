!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_closeEnergyProfileFile
!!
!! NAME
!!
!!  thsc_closeEnergyProfileFile
!!
!! SYNOPSIS
!!
!!  call thsc_closeEnergyProfileFile ()
!!
!! DESCRIPTION
!!
!!  Closes the energy profile file that was used during the Thomson scattering progress.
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

subroutine thsc_closeEnergyProfileFile ()

  implicit none

  return
end subroutine thsc_closeEnergyProfileFile
