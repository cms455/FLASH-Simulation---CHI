!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_dZFunction
!!
!! NAME
!!
!!  thsc_dZFunction
!!
!! SYNOPSIS
!!
!!  call thsc_dZFunction (real (in)  :: x,
!!                        real (out) :: dZreal,
!!                        real (out) :: dZimag)
!!
!! DESCRIPTION
!!
!!  This routine calculates the derivative of the plasma dispersion function (Z-function) for a real
!!  argument x. For values of x between -10 and 10 an interpolation table is used. Outside of this
!!  range the asymptotic series expansion approximation is used.
!!
!!  The real and imaginary values of the dZ function tables are tabulated from -xMax to +xMax in steps
!!  of xStep. In our case we have xMax = 10.0 and xStep = 0.01, which are declared as parameters. Both
!!  real and imaginary dZ function tables must be present when calling this routine. 
!!
!!  Theory:
!!
!!  The Z-function for real and imaginary arguments is defined as:
!!
!!                                         +inf
!!                     Z(x) = 1/sqrt(pi) *  int [e^(-z^2)/(z-x) dz
!!                                         -inf
!!
!!  where z is over the entire complex field. If Im(x) = 0, i.e. if the argument is real, then Z(x)
!!  can be expressed as:
!!
!!                                           x
!!                     Z(x) = -2 e^(-x^2) * int e^(t^2) dt  +  i sqrt(pi) e^(-x^2)
!!                                           0
!!
!!  and it's derivative wrt x is given by:
!!
!!                 dZ(x)/dx = -2 * [1 + x * Z(x)]
!!
!!  For large arguments x >> 0, the real part of the Z(x) expression can be expanded in a converging
!!  series:
!!
!!                                 x
!!                  -2 e^(-x^2) * int e^(t^2) dt -> approx. -1/x - 1/2x^3 + O[1/x^5]
!!                                 0
!!
!!  which, when inserted into the derivative expression gives:
!!
!!                  dZ(x)/dx -> approx. 1/x^2 + O[1/x^4]
!!
!!  When x >> 0, the imaginary part of Z(x) becomes approx 0.
!!
!! ARGUMENTS
!!
!!  x      : the real argument of the Z-function
!!  dZreal : the real part of the Z-function derivative
!!  dZimag : the imaginary part of the Z-function derivative
!!
!! NOTES
!!        
!!  none
!!
!!***

subroutine thsc_dZFunction (x, dZreal, dZimag)

  implicit none

  real, intent (in)  :: x
  real, intent (out) :: dZreal
  real, intent (out) :: dZimag

  dZreal = 0.0
  dZimag = 0.0

  return
end subroutine thsc_dZFunction
