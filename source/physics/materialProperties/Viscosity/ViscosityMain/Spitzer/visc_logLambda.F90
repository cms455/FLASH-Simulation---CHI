!!****if* source/physics/materialProperties/Viscosity/ViscosityMain/visc_logLambda
!!
!! NAME
!!
!!  visc_logLambda
!!
!! SYNOPSIS
!!
!!  call visc_logLambda(real(IN)  :: tele,
!!                      real(IN)  :: nele,
!!                      real(IN)  :: tion,
!!                      real(IN)  :: zbar,
!!                      real(OUT) :: ll)
!!
!! DESCRIPTION
!!
!! Computes the log of Lambda (Coulomb logarithm) for electron viscosity.
!!
!! Used in connection with Viscosity implementations that do not provide
!! their own variant.
!!
!! ARGUMENTS
!!
!!   tele      :   electron temperature
!!   nele      :   electron number density
!!   tion      :   ion temperature, unused by this implementation
!!   zbar      :   Zbar
!!   ll        :   log of Lambda
!!
!! SEE ALSO
!!
!!  Viscosity 
!!***

#include "constants.h"

subroutine visc_logLambda(tele, nele, tion, zbar, ll)
  use visc_commonData, ONLY: visc_mele, visc_boltz, visc_hbar, visc_qele
  implicit none

  ! This subroutine computes the Coulomb logarithm. The formula used
  ! comes from Atzeni.

  real, intent(in)  :: tele ! electron temperature [K]
  real, intent(in)  :: nele ! electron number density [cm^-3]
  real, intent(in)  :: tion ! ion temperature [K] - unused
  real, intent(in)  :: zbar ! the average ionization [unitless]
  real, intent(out) :: ll   ! the coulomb logarithm [unitless]

  real :: bmax, bmin, bmin_classic, bmin_quantum
  real, parameter :: ll_floor = 1.0

  bmax = sqrt(visc_boltz * tele / (4*PI * visc_qele**2 * nele))

  bmin_classic = zbar * visc_qele**2 / (3*visc_boltz*tele)
  bmin_quantum = visc_hbar / (2*sqrt(3*visc_boltz*tele*visc_mele))
  bmin = max(bmin_classic, bmin_quantum)

  ll = max(log(bmax/bmin), ll_floor)

end subroutine visc_logLambda

