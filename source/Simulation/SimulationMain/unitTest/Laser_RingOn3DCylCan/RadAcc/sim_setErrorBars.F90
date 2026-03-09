!!****if* source/Simulation/SimulationMain/unitTest/Laser_RingOn3DCylCan/RadAcc/sim_setErrorBars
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

  use Simulation_data,    ONLY : sim_minRelRadiusErrorBar, &
                                 sim_maxRelRadiusErrorBar, &
                                 sim_minRelSpeedErrorBar,  &
                                 sim_maxRelSpeedErrorBar,  &
                                 sim_minRelPowerErrorBar,  &
                                 sim_maxRelPowerErrorBar

  implicit none
!
!
!     ...Set the min/max bounds of the errors. They also depend on the number of rays launched,
!        so these are for the current specified # of rays in the flash.par file (1,000,000 rays).
!        Errors are valid for refinement levels from 1 up to 6.
!
!
  sim_minRelRadiusErrorBar = 0.999999
  sim_maxRelRadiusErrorBar = 1.000001
  sim_minRelSpeedErrorBar  = 0.999999
  sim_maxRelSpeedErrorBar  = 1.000001
  sim_minRelPowerErrorBar  = 0.999999
  sim_maxRelPowerErrorBar  = 1.000001
!
!
!     ...Ready!
!
!
  return
end subroutine sim_setErrorBars
