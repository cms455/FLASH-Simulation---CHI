!!****if* source/Simulation/SimulationMain/unitTest/ProtonEmission/Validation/pem_avReactivityDdpT
!!
!! NAME
!!
!!  pem_avReactivityDdpT
!!
!! SYNOPSIS
!!
!!  pem_avReactivityDdpT (real (in) :: T)
!!
!! DESCRIPTION
!!
!!  Overriding version of the original. Delivers an average reactivity of 1.0 no matter
!!  what the temperature.
!!
!! ARGUMENTS
!!
!!  T : the deuterium temperature in keV
!!
!! NOTES
!!        
!!  none
!!
!!***

real function pem_avReactivityDdpT (T)

  use Driver_interface,  ONLY : Driver_abortFlash

  implicit none

  real, intent (in) :: T
!
!
!     ...Return 1.0 always.
!
!
  pem_avReactivityDdpT = 1.0
!
!
!     ...Ready!
!
!
  return
end function pem_avReactivityDdpT
