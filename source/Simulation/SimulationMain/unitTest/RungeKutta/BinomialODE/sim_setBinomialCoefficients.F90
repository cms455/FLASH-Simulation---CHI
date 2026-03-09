!!****if* source/Simulation/SimulationMain/unitTest/RungeKutta/BinomialODE/sim_setBinomialCoefficients
!!
!! NAME
!!
!!  sim_setBinomialCoefficients
!!
!! SYNOPSIS
!!
!!  sim_setBinomialCoefficients ()
!!
!! DESCRIPTION
!!
!!  Calculates all needed binomial coefficients using Pascal's triangle.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!  Assumes proper 2D binomial array to be in place. The binomial coefficient equal
!!  to k!/(k-i)!i! is placed in the binomial coeffient array index (i+1,k). The index
!!  k has range 1 to n, where n is the maximum number for which binomial coefficients
!!  are created. The index i has range 0 to k and coefficients for these indices are
!!  placed into the array from 1 to k+1. The 2D array of size (n+1,n) must have been
!!  allocated beforehand.
!!
!!***

subroutine sim_setBinomialCoefficients

  use Simulation_data,  ONLY : sim_binomialCoeffs, &
                               sim_orderODE

  implicit none

  integer :: i,k,n
!
!
!     ...Use Pascal triangle technique to generate all binomial coefficients of
!        needed order.
!
!
  n = sim_orderODE

  sim_binomialCoeffs (1,1) = 1.0
  sim_binomialCoeffs (2,1) = 1.0

  do k = 2,n
     sim_binomialCoeffs (k+1,k) = 1.0
     do i = k,2,-1
        sim_binomialCoeffs (i,k) = sim_binomialCoeffs (i,k-1) + sim_binomialCoeffs (i-1,k-1)
     end do
     sim_binomialCoeffs (1,k) = 1.0
  end do

  do k = 1,n
     write (*,'(a,i2,a,20f10.0)') ' n = ',k,' Coeffs = ',(sim_binomialCoeffs (i,k),i=1,k+1)
  end do
!
!
!     ...Ready!
!
!
  return
end subroutine sim_setBinomialCoefficients
!
!
!     ...Below is the code, if only the last row of n+1 binomial coeffs corresponding
!        to the number n are needed.
!
!
!  do k = 1, n
!     sim_binomialCoeffs (k+1) = 1.0
!     do i = k,2,-1
!        sim_binomialCoeffs (i) = sim_binomialCoeffs (i) + sim_binomialCoeffs (i-1)
!     end do
!     sim_binomialCoeffs (1) = 1.0
!  end do
