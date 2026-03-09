!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_dZFunction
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
!!  Note, that the imaginary part of dZ(x)/dx can always be calculated exactly as:
!!
!!                 Im[dZ(x)/dx] = -2 * x * sqrt (pi) e^(-x^2)
!!
!!  While the real part cannot be expressed analytically, it is possible to give accurate expansions
!!  for both small and large real arguments. For small real arguments we can use:
!!
!!                 Re[dZ(x)/dx] = -2 + 4x^2 * [1 - (2/3)x^2 + (4/15)x^4 - (8/105)x^6 + ...]
!!                              = -2 + 4x^2 - (8/3)x^4 + (16/15)x^6 - (32/105)x^8
!!
!!  which gives accurate results within 10^(-16) error for x < 0.01. For large real arguments we can use:
!!
!!                 Re[dZ(x)/dx] = 1/x^2 + 3/2x^4 + 15/4x^6 + 105/8x^8 + 945/16x^10
!!
!!  which gives accurate results within 10^(-16) error for x > 10.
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

  use Driver_interface,       ONLY : Driver_abortFlash

  use ThomsonScattering_data, ONLY : thsc_dZfunctionTableImag, &
                                     thsc_dZfunctionTableReal

  implicit none

#include "constants.h"

  real, intent (in)  :: x
  real, intent (out) :: dZreal
  real, intent (out) :: dZimag

  integer :: xL, xM, xU

!  real    :: iL, iU
  real    :: rL, rU
  real    :: xF, xT
  real    :: y, z

  real, parameter :: c32o105  = 3.0476190476190476e-1
  real, parameter :: c16o15   = 1.0666666666666667
  real, parameter :: c8o3     = 2.6666666666666667
  real, parameter :: sqrtPi   = 1.7724538509055160
  real, parameter :: xMax     = 10.0
  real, parameter :: xStepInv = 100.0   ! corresponds to xStep = 0.01
!
!
!     ...Check the size of the supplied tables. Since the tables should contain
!        all tabulated values for -xMax to +xMax in steps of xStep, the size
!        must be equal to:
!
!                  1 + int (2 * xMax / xStep)
!
  xM = size (thsc_dZfunctionTableReal)

  if (xM /= 1 + int (2 * xMax * xStepInv)) then
      call Driver_abortFlash ("thsc_dZFunction: Bad real dZ function table size!")
  end if

  if (size (thsc_dZfunctionTableImag) /= xM) then
      call Driver_abortFlash ("thsc_dZFunction: Bad imag dZ function table size!")
  end if
!
!
!     ...Always evaluate the imaginary part exactly.
!
!
  y = x * x
  dZimag = - 2 * x * sqrtPi * exp (-y)
!
!
!     ...If the argument is small or large, use asymptotic series expansion.
!        Otherwise perform linear interpolation on table data.
!
!
  if (abs (x) > 10.0) then

      z = 1.0 / y
      dZreal = ((((59.0625 * z + 13.125) * z + 3.75) * z + 1.5) * z + 1.0) * z

  else if (abs (x) < 0.01) then

      dZreal = (((- c32o105 * y + c16o15) * y - c8o3) * y + 4.0) * y - 2.0

  else
      xT = (xMax + x) * xStepInv                             ! table index position along x-axis
      xL = int (xT)                                          ! integer index x position - 1
      xF = xT - real (xL)                                    ! fraction of x from integer x position
      xL = xL + 1                                            ! lower index x position in tables
      xU = min (xL+1,xM)                                     ! upper index x position in tables
      rL = thsc_dZfunctionTableReal (xL)
      rU = thsc_dZfunctionTableReal (xU)
      dZreal = rL + (rU - rL) * xF

!      iL = thsc_dZfunctionTableImag (xL)
!      iU = thsc_dZfunctionTableImag (xU)
!      dZimag = iL + (iU - iL) * xF

  end if
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_dZFunction
