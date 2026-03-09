!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere3Din2D/sim_minmaxReduceOperation
!!
!! NAME
!!
!!  sim_minmaxReduceOperation
!!
!! SYNOPSIS
!!
!!  call sim_minmaxReduceOperation (real (in)    :: v (1:2),
!!                                  real (inout) :: w (1:2))
!!
!! DESCRIPTION
!!
!!  This routine sets up a user defined reduce operation (to be commited for MPI reduce
!!  operations) as follows:
!!
!!                  w (1) = min (w (1), v (1))
!!                  w (2) = max (w (2), v (2))
!!
!! ARGUMENTS
!!
!!  v : the 2 vector elements to reduce
!!  w : the 2 vector elements that have been reduced by v
!!
!! NOTES
!!
!!***

subroutine sim_minmaxReduceOperation (v,w)

  implicit none

  real, intent (in)    :: v (1:2)
  real, intent (inout) :: w (1:2)
!
!
!     ...Perform reduction.
!
!
  w (1) = min (w (1), v (1))
  w (2) = max (w (2), v (2))
!
!
!     ...Ready!
!
!
  return
end subroutine sim_minmaxReduceOperation
