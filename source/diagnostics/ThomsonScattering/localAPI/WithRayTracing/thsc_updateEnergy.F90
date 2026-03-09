!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_updateEnergy
!!
!! NAME
!!
!!  thsc_updateEnergy
!!
!! SYNOPSIS
!!
!!  call thsc_updateEnergy ()
!!
!! DESCRIPTION
!!
!!  Collects and updates the energy in/out variables on the master processor from all the
!!  local processors.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!  On exit, only the master has the meaningful energy balance information.
!!
!!***

subroutine thsc_updateEnergy ()

  implicit none
   
  return
end subroutine thsc_updateEnergy
