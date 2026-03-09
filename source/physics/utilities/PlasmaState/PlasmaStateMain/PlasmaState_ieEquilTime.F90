!!****if* source/physics/utilities/PlasmaState/PlasmaStateMain/PlasmaState_ieEquilTime
!!
!! NAME
!!
!!  PlasmaState_ieEquilTime
!!
!! SYNOPSIS
!!
!!  call PlasmaState_ieEquilTime(real(IN)  :: tele,
!!                               real(IN)  :: tion,
!!                               real(IN)  :: ll,
!!                               real(IN)  :: zbar,
!!                               real(IN)  :: nion,
!!                               real(IN), :: mion,
!!                               real(OUT) :: eqtime)
!!
!! DESCRIPTION
!!
!! Computes ion-electron equilibration time (s) 
!!
!!
!! ARGUMENTS
!!
!!   tele      :   electron temperature
!!   tion      :   ion temperature
!!   ll        :   log of Lambda
!!   zbar      :   average ionization state
!!   nion      :   ion number density
!!   mion      :   ion mass
!!   eqtime    :   equilibration time
!!
!!***

#include "constants.h"

subroutine PlasmaState_ieEquilTime(tele, tion, ll, zbar, nion, mion, eqtime)

  use PlasmaState_data, ONLY: pls_mele
  use PlasmaState_interface, ONLY: PlasmaState_tau
  implicit none

  real, intent(in)           :: tele   ! electron temperature [K]
  real, intent(in)           :: tion   ! ion temperature [K]
  real, intent(in)           :: ll     ! the coulomb logarithm [unitless]
  real, intent(in)           :: zbar   ! average ionization state
  real, intent(in)           :: nion   ! ion number density [cm^-3]
  real, intent(in)           :: mion   ! ion mass [g]
  real, intent(out)          :: eqtime ! equilibration time [s]

  real :: tau

  !! electron-ion collision time
  call PlasmaState_tau(ELE_ION, tele, ll, zbar, nion, tau)

  !! rescale tau to equilibration time
  eqtime = tau / (sqrt(pls_mele)*tele**1.5) * &
           (mion * tele + pls_mele * tion)**1.5 / &
           (2.*sqrt(mion*pls_mele))

  return

end subroutine PlasmaState_ieEquilTime

