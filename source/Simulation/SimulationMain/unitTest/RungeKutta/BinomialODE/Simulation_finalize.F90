!!****if* source/Simulation/SimulationMain/unitTest/RungeKutta/BinomialODE/Simulation_finalize
!!
!! NAME
!!
!!  Simulation_finalize
!!
!! SYNOPSIS
!!
!!  Simulation_finalize ()
!!
!! DESCRIPTION
!!
!!  Finalizes the Runge Kutta binomial ODE unit test.
!!
!!***

subroutine Simulation_finalize ()

  use  Simulation_data,  ONLY : sim_binomialCoeffs, &
                                sim_derangements

  implicit none
!
!
!    ...Deallocate used arrays.
!
!
  if (allocated (sim_binomialCoeffs)) deallocate (sim_binomialCoeffs)
  if (allocated (sim_derangements)  ) deallocate (sim_derangements)
!
!
!    ...Ready!
!
!
  return
end subroutine Simulation_finalize
