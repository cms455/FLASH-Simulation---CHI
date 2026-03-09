!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_protonSpeed
!!
!! NAME
!!
!!  pem_protonSpeed
!!
!! SYNOPSIS
!!
!!  pem_protonSpeed (real (in) :: EMeV)
!!
!! DESCRIPTION
!!
!!  Given the proton energy E in MeV, this function calculates the resulting
!!  relativistic proton speed:
!!
!!               v  =  c * sqrt (1.0 - (mc2 / (E + mc2)) ** 2) 
!!
!!  where E is in erg, m is the proton mass in g, c is the light speed in cm/s.
!!
!! ARGUMENTS
!!
!!  EMeV : the proton energy in MeV
!!
!! NOTES
!!        
!!  none
!!
!!***

real function pem_protonSpeed (EMeV)

  use ProtonEmission_data,  ONLY : pem_MeV2erg,             &
                                   pem_protonMass,          &
                                   pem_speedOfLight,        &
                                   pem_speedOfLightSquared

  implicit none

  real, intent (in) :: EMeV

  real :: Eerg, mc2, v
!
!
!     ...Calculate proton speed in cm/s.
!
!
  Eerg = EMeV * pem_MeV2erg
  mc2  = pem_protonMass * pem_speedOfLightSquared
  v    = sqrt (1.0 - (mc2 / (Eerg + mc2)) ** 2)        ! in units of light speed

  pem_protonSpeed = v * pem_speedOfLight
!
!
!     ...Ready!
!
!
  return
end function pem_protonSpeed
