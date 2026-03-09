!!****if* source/Simulation/SimulationMain/unitTest/RungeKutta/BinomialODE/sim_setDerangements
!!
!! NAME
!!
!!  sim_setDerangements
!!
!! SYNOPSIS
!!
!!  sim_setDerangements ()
!!
!! DESCRIPTION
!!
!!  Calculates all needed derangement values for the given ODE order. The derangement
!!  value !n for an integer n is the number of out-of-place permutations of n, i.e. all
!!  permutations which do not leave any element in its original place. The following
!!  recursive formula is used:
!!
!!               !n = (n-1) * [!(n-1) + !(n-2)]
!!
!!  starting with values !0 = 1 and !1 = 0.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!  Assumes proper derangement array to be in place. The number of derangements for
!!  an integer n is placed in the derangement array index n.
!!
!!***

subroutine sim_setDerangements

  use Simulation_data,  ONLY : sim_derangements, &
                               sim_orderODE

  implicit none

  integer :: i
!
!
!     ...Build up the derangement numbers up to given order.
!
!
  sim_derangements (0) = 1.0
  sim_derangements (1) = 0.0

  if (sim_orderODE > 1) then
      do i = 2, sim_orderODE
         sim_derangements (i) = (i-1) * (sim_derangements (i-1) + sim_derangements (i-2))
      end do
  end if

  write (*,*) (sim_derangements (i),i=0,sim_orderODE)
!
!
!     ...Ready!
!
!
  return
end subroutine sim_setDerangements
