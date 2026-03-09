!!****if* source/Simulation/SimulationMain/unitTest/Laser_RingOn3DCylCan/AngAcc/sim_setErrorBars
!!
!!  NAME 
!!
!!   sim_setErrorBars
!!
!!  SYNOPSIS
!!
!!   sim_setErrorBars ()
!!
!!  DESCRIPTION
!!
!!   This routine sets the error bars for the simulation. These were determined
!!   from previous runs.
!!
!!***

subroutine sim_setErrorBars ()

  use Simulation_data,    ONLY : sim_minRelSpeedErrorBar,  &
                                 sim_maxRelSpeedErrorBar,  &
                                 sim_minRayPowerErrorBar,  &
                                 sim_maxRayPowerErrorBar

  implicit none
!
!
!     ...Set the min/max bounds of the errors. Since these depend on the refinement level,
!        each level has its own min/max bound. They also depend on the number of rays launched,
!        so these are for the current specified # of rays in the flash.par file (1,000,000 rays).
!
!
  sim_minRelSpeedErrorBar (1) = 0.99995165  ! vs 1.0
  sim_minRelSpeedErrorBar (2) = 0.99998460  ! vs 1.0
  sim_minRelSpeedErrorBar (3) = 0.99999557  ! vs 1.0
  sim_minRelSpeedErrorBar (4) = 0.99999875  ! vs 1.0
  sim_minRelSpeedErrorBar (5) = 0.99999965  ! vs 1.0
  sim_minRelSpeedErrorBar (6) = 0.99999990  ! vs 1.0

  sim_maxRelSpeedErrorBar (1) = 1.00000000  ! vs 1.0
  sim_maxRelSpeedErrorBar (2) = 1.00000000  ! vs 1.0
  sim_maxRelSpeedErrorBar (3) = 1.00000000  ! vs 1.0
  sim_maxRelSpeedErrorBar (4) = 1.00000000  ! vs 1.0
  sim_maxRelSpeedErrorBar (5) = 1.00000000  ! vs 1.0
  sim_maxRelSpeedErrorBar (6) = 1.00000000  ! vs 1.0
!
!
!     ...Theoretical value = 1/2.
!
!
  sim_minRayPowerErrorBar (1) = 0.49999178  ! vs 0.5000000
  sim_minRayPowerErrorBar (2) = 0.49999750  ! vs 0.5000000
  sim_minRayPowerErrorBar (3) = 0.49999940  ! vs 0.5000000
  sim_minRayPowerErrorBar (4) = 0.49999995  ! vs 0.5000000
  sim_minRayPowerErrorBar (5) = 0.50000000  ! vs 0.5000000
  sim_minRayPowerErrorBar (6) = 0.50000015  ! vs 0.5000000
!
!
!     ...Theoretical value = (1/2)^(sqrt(3)/2) = 0.548656307656195.
!
!
  sim_maxRayPowerErrorBar (1) = 0.54865980  ! vs 0.54865630.....
  sim_maxRayPowerErrorBar (2) = 0.54865854  ! vs 0.54865630.....
  sim_maxRayPowerErrorBar (3) = 0.54865775  ! vs 0.54865630.....
  sim_maxRayPowerErrorBar (4) = 0.54865724  ! vs 0.54865630.....
  sim_maxRayPowerErrorBar (5) = 0.54865691  ! vs 0.54865630.....
  sim_maxRayPowerErrorBar (6) = 0.54865671  ! vs 0.54865630.....
!
!
!     ...Ready!
!
!
  return
end subroutine sim_setErrorBars
