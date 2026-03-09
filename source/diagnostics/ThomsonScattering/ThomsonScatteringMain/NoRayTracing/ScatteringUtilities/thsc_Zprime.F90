!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/ScatteringUtilities/thsc_Zprime
!!
!! NAME
!!
!!  thsc_Zprime
!!
!! SYNOPSIS
!!
!!  call thsc_Zprime (integer (in)  :: nPoints,
!!                    real    (in)  :: xi  (1:nPoints),
!!                    real    (out) :: Zpr (1:nPoints),
!!                    real    (out) :: Zpi (1:nPoints))
!!
!! DESCRIPTION
!!
!!  This routine calculates the derivative of the Z-function given an array of normalized
!!  phase velocities (xi) as defined in Chapter 5. For values of xi between -10 and 10 a
!!  table is used. Outside of this range the asymptotic approximation (see Eqn. 5.2.10) is
!!  used.
!!
!!  The real and imaginary values of the tables (thsc_rdWT and thsc_idWT tables) are tabulated
!!  from -xiMax to +xiMax in steps of xiStep. In our case we have xiMax = 10.0 and xiStep = 0.01,
!!  which are declared as parameters. Both tables thsc_rdWT and thsc_idWT must be present when
!!  calling this routine. 
!!
!! ARGUMENTS
!!
!!  nPoints       : the number of phase velocities
!!  xi            : the phase velocities
!!  Zpr           : the real part of the Z-function derivative
!!  Zpi           : the imaginary part of the Z-function derivative
!!
!! NOTES
!!        
!!  none
!!
!!***

subroutine thsc_Zprime (nPoints, xi, Zpr, Zpi)

  use Driver_interface,       ONLY : Driver_abortFlash

  use ThomsonScattering_data, ONLY : thsc_rdWT, &
                                     thsc_idWT

  implicit none

#include "constants.h"

  integer, intent (in)  :: nPoints
  real,    intent (in)  :: xi  (1:nPoints)
  real,    intent (out) :: Zpr (1:nPoints)
  real,    intent (out) :: Zpi (1:nPoints)

  integer :: n
  integer :: xL,xM,xU

  real    :: x, xStep
  real    :: xiValue

  real, parameter :: xiMax = 10.0
  real, parameter :: xiStep = 0.01
!
!
!     ...Check the size of the supplied tables. Since the tables should contain
!        all tabulated values for -xiMax to +xiMax in steps of xiStep, the size
!        must be equal to:
!
!                  1 + int (2 * xiMax / xiStep)
!
  xM = size (thsc_rdWT)

  if (xM /= 1 + int (2 * xiMax / xiStep)) then
      call Driver_abortFlash ("thsc_Zprime: Bad rdWT table size!")
  end if

  if (size (thsc_idWT) /= xM) then
      call Driver_abortFlash ("thsc_Zprime: Bad idWT table size!")
  end if
!
!
!     ...Loop over all points and interpolate.
!
!
  do n = 1,nPoints

     xiValue = xi (n)

     if (abs (xiValue) > 10.0) then
         Zpr (n) = 1.0 / (xiValue * xiValue)
         Zpi (n) = 0.0
     else
         x  = (xiMax + xiValue) / xiStep                           ! position along x-axis
         xL = int (x)                                              ! integer x position
         xStep = x - real (xL)                                     ! fraction of x from integer x position
         xL = xL + 1                                               ! lower x position in tables
         xU = min (xL+1,xM)                                        ! upper x position in tables

         Zpr (n) = thsc_rdWT (xL) + (thsc_rdWT (xU) - thsc_rdWT (xL)) * xStep
         Zpi (n) = thsc_idWT (xL) + (thsc_idWT (xU) - thsc_idWT (xL)) * xStep

     end if

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_Zprime
