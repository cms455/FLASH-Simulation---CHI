!!****if* source/physics/materialProperties/Viscosity/ViscosityMain/visc_logLambdaII
!!
!! NAME
!!
!!  visc_logLambdaII
!!
!! SYNOPSIS
!!
!!  call visc_logLambdaII(real(in) :: tion,
!!                        real(in) :: tele,
!!                        real(in) :: nele,
!!                        real(in) :: zbar,
!!                        real(out) :: ll)
!!
!! DESCRIPTION
!!
!! Computes log lambda for the ion thermal conduction
!!
!! Used in connection with Viscosity implementations that do not provide
!! their own variant.
!! 
!! ARGUMENTS
!!
!!   tion : Ion temperature
!!
!!   tele : Electron temperature
!!
!!   nele : Electron density
!!
!!   zbar : zbar
!!
!!   ll : log lambda
!!
!!
!!
!!***

subroutine visc_logLambdaII(tion, tele, nele, zbar, ll)
#include "constants.h"

  use visc_commonData, ONLY: visc_boltz
  use visc_commonData, ONLY: visc_qele
  implicit none

  ! This subroutine computes the Coulomb logarithm. The formula used
  ! comes from Atzeni.

  real, intent(in)  :: tion ! ion temperature [K]
  real, intent(in)  :: tele ! electron temperature [K]
  real, intent(in)  :: nele ! electron number density [cm^-3]
  real, intent(in)  :: zbar ! the average ionization [unitless]
  real, intent(out) :: ll   ! the coulomb logarithm [unitless]

  real :: bmax
  real :: bmin
  real, parameter :: ll_floor = 1.0

  bmax = sqrt(visc_boltz * tele / (4*PI * visc_qele**2 * nele))
  bmin = zbar**2 * visc_qele**2 / (3*visc_boltz*tion)

  ll = max(log(bmax/bmin), ll_floor)

end subroutine visc_logLambdaII
