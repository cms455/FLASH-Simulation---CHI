!!****if* source/Simulation/SimulationMain/unitTest/Laser_RingOn3DCylCan/AngAcc/ed_inverseBremsstrahlungRate
!!
!! NAME
!!
!!  ed_inverseBremsstrahlungRate
!!
!! SYNOPSIS
!!
!!  ed_inverseBremsstrahlungRate (real (in) :: Z,
!!                                real (in) :: e,
!!                                real (in) :: Me,
!!                                real (in) :: k,
!!                                real (in) :: T,
!!                                real (in) :: Ne,
!!                                real (in) :: Nc,
!!                                real (in) :: lnLambda)
!!
!! DESCRIPTION
!!
!!  Special overriding version for computation of the inverse Bremsstrahlung rate.
!!  The rate is set equal to:
!!
!!            nu = - c * ln (0.5) / 2
!!
!!  to achieve a laser power reduction of 1/2 when the ray travels with speed of
!!  light 'c' through the 3D cylindrical can at it's greatest diameter of 1 cm.
!!
!! ARGUMENTS
!!
!!  Z        : Average ionization number
!!  e        : electron charge            (in esu   = g^(1/2) cm^(3/2) / s)
!!  Me       : electron mass              (in g)
!!  k        : Boltzmann constant         (in erg/K = g cm^2 / s^2 K)
!!  T        : electron Temperature       (in K)
!!  Ne       : electron density           (in cm^-3)
!!  Nc       : electron critical density  (in cm^-3)
!!  lnLambda : the Coulomb factor         (dimensionless)
!!
!! NOTES
!!
!!***

real function ed_inverseBremsstrahlungRate (Z,e,Me,k,T,Ne,Nc,lnLambda)

  use EnergyDeposition_data, ONLY : ed_speedOfLight

  implicit none

#include "constants.h"

  real, intent (in) :: Z
  real, intent (in) :: e
  real, intent (in) :: Me
  real, intent (in) :: k
  real, intent (in) :: T
  real, intent (in) :: Ne
  real, intent (in) :: Nc
  real, intent (in) :: lnLambda

  real :: dummy

  real, parameter :: halfLnHalf = - 3.4657359027997e-1   ! this is: log (0.5) / 2
!
!
!     ...Perform dummy operation to avoid compiler warning messages of unused variables.
!
!
  dummy = Z
  dummy = e
  dummy = Me
  dummy = k
  dummy = T
  dummy = Ne
  dummy = Nc
  dummy = lnLambda
!
!
!     ...Set the rate.
!
!
  ed_inverseBremsstrahlungRate = - ed_speedOfLight * halfLnHalf
!
!
!     ...Ready!
!
!
  return
end function ed_inverseBremsstrahlungRate
