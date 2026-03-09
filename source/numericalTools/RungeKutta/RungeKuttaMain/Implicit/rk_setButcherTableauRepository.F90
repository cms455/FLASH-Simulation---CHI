!!****if* source/numericalTools/RungeKutta/RungeKuttaMain/Implicit/rk_setButcherTableauRepository
!!
!! NAME
!!
!!  rk_setButcherTableauRepository
!!
!! SYNOPSIS
!!
!!  call rk_setButcherTableauRepository ()
!!
!! DESCRIPTION
!!
!!  This routine sets up the whole collection of implicit Butcher tableaus the Runge Kutta
!!  integrator is able to handle. It is the repository from which the implicit Runge Kutta
!!  stepper will choose its appropriate tableaus.
!!
!! ARGUMENTS
!!
!!  none
!!
!!***

subroutine rk_setButcherTableauRepository ()

  use RungeKutta_data,   ONLY : rk_aTableauGaussLeg34, &
                                rk_bTableauGaussLeg34, &
                                rk_cTableauGaussLeg34, &
                                rk_aTableauGaussLeg56, &
                                rk_bTableauGaussLeg56, &
                                rk_cTableauGaussLeg56

  implicit none

  real :: sqrt3
  real :: sqrt15
!
!
!     ...Add the Gauss-Legendre 3(4) tableaus to the repository.
!
!
  sqrt3 = sqrt (3.0)

  rk_cTableauGaussLeg34 (1) = 1.0 / 2.0 - sqrt3 / 6.0
  rk_cTableauGaussLeg34 (2) = 1.0 / 2.0 + sqrt3 / 6.0

  rk_bTableauGaussLeg34 (1,1) = 1.0 / 2.0
  rk_bTableauGaussLeg34 (2,1) = 1.0 / 2.0

  rk_bTableauGaussLeg34 (1,2) = 1.0 / 2.0 + sqrt3 / 2.0
  rk_bTableauGaussLeg34 (2,2) = 1.0 / 2.0 - sqrt3 / 2.0

  rk_aTableauGaussLeg34 (1,1) = 1.0 / 4.0
  rk_aTableauGaussLeg34 (2,1) = 1.0 / 4.0 + sqrt3 / 6.0
  rk_aTableauGaussLeg34 (1,2) = 1.0 / 4.0 - sqrt3 / 6.0
  rk_aTableauGaussLeg34 (2,2) = 1.0 / 4.0
!
!
!     ...Add the Gauss-Legendre 5(6) tableaus to the repository.
!
!
  sqrt15 = sqrt (15.0)

  rk_cTableauGaussLeg56 (1) = 1.0 / 2.0 - sqrt15 / 10.0
  rk_cTableauGaussLeg56 (2) = 1.0 / 2.0
  rk_cTableauGaussLeg56 (3) = 1.0 / 2.0 + sqrt15 / 10.0

  rk_bTableauGaussLeg56 (1,1) = 5.0 / 18.0
  rk_bTableauGaussLeg56 (2,1) = 4.0 / 9.0
  rk_bTableauGaussLeg56 (3,1) = 5.0 / 18.0

  rk_bTableauGaussLeg56 (1,2) = - 5.0 / 6.0
  rk_bTableauGaussLeg56 (2,2) =   8.0 / 3.0
  rk_bTableauGaussLeg56 (3,2) = - 5.0 / 6.0

  rk_aTableauGaussLeg56 (1,1) = 5.0 / 36.0
  rk_aTableauGaussLeg56 (2,1) = 5.0 / 36.0 + sqrt15 / 24.0
  rk_aTableauGaussLeg56 (3,1) = 5.0 / 36.0 + sqrt15 / 30.0
  rk_aTableauGaussLeg56 (1,2) = 2.0 / 9.0  - sqrt15 / 15.0
  rk_aTableauGaussLeg56 (2,2) = 2.0 / 9.0
  rk_aTableauGaussLeg56 (3,2) = 2.0 / 9.0  + sqrt15 / 15.0
  rk_aTableauGaussLeg56 (1,3) = 5.0 / 36.0 - sqrt15 / 30.0
  rk_aTableauGaussLeg56 (2,3) = 5.0 / 36.0 - sqrt15 / 24.0
  rk_aTableauGaussLeg56 (3,3) = 5.0 / 36.0
!
!
!   ...Ready! 
!
!
  return
end subroutine rk_setButcherTableauRepository
