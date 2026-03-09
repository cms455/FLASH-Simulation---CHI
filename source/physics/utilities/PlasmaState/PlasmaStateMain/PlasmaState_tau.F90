!!****if* source/physics/utilities/PlasmaState/PlasmaStateMain/PlasmaState_tau
!!
!! NAME
!!
!!  PlasmaState_tau
!!
!! SYNOPSIS
!!
!!  call PlasmaState_tau(integer(IN)  :: comp,
!!                          real(IN)  :: temp,
!!                          real(IN)  :: ll,
!!                          real(IN)  :: Z,
!!                          real(IN)  :: n,
!!                          real(OUT) :: tau,
!!                 real(IN), OPTIONAL :: mion)
!!
!! DESCRIPTION
!!
!! Computes collision time (s) for 
!! electron-electron (ee), electron-ion (ei), or ion-ion (ii) collisions.
!! tau here is equivalent to Braginskii
!!
!!
!! ARGUMENTS
!!
!!   comp      :   component (ee, ei, or ii)
!!   temp      :   temperature
!!   ll        :   log of Lambda
!!   Z         :   average ionization state
!!   n         :   number density
!!   tau       :   collision time
!!   mion      :   ion mass
!!
!!***

#include "constants.h"

subroutine PlasmaState_tau(comp, temp, ll, Z, n, tau, mion)

  use PlasmaState_data, ONLY: pls_mele, pls_boltz, pls_qele
  implicit none

  integer, intent(in)        :: comp   ! logLambda component (ee, ei, or ii)
  real, intent(in)           :: temp   ! temperature [K]
  real, intent(in)           :: ll     ! the coulomb logarithm [unitless]
  real, intent(in)           :: Z      ! average ionization state
  real, intent(in)           :: n      ! number density [cm^-3]
  real, intent(out)          :: tau    ! collision time [s]
  real, intent(in),optional  :: mion   ! ion mass [g]

  real :: zbar

  !! use a floor of 1 to avoid unphysically large tau
  zbar = max(Z, 1.)

  select case (comp)
  case (ELE_ELE)
     !! temp = tele, n = nele
     !! ll should be electron-electron (llee)
     !! Note zbar is not used
     tau = (3.*sqrt(pls_mele)*(pls_boltz*temp)**1.5) / &
           (4.*sqrt(2.*PI) * ll * pls_qele**4 * n)
  case (ELE_ION)
     !! temp = tele, n = nion
     !! ll should be electron-ion (llei)
     tau = (3.*sqrt(pls_mele)*(pls_boltz*temp)**1.5) / &
           (4.*sqrt(2.*PI) * ll * pls_qele**4 * zbar**2 * n)
  case (ION_ION)
     !! temp = tion, n = nion
     !! ll should be ion-ion (llii)
     !! Note mion used instead of pls_mele
     tau = (3.*sqrt(mion)*(pls_boltz*temp)**1.5) / &
           (4.*sqrt(PI) * ll * pls_qele**4 * zbar**4 * n)
  end select

  return

end subroutine PlasmaState_tau

