!!****if* source/Simulation/SimulationMain/unitTest/RungeKutta/BinomialODE/Simulation_init
!!
!! NAME
!!
!!  Simulation_init
!!
!! SYNOPSIS
!!
!!  Simulation_init ()
!!
!! DESCRIPTION
!!
!!  Initializes the parameters for the Runge Kutta binomial ODE unit test.
!!
!!***

subroutine Simulation_init ()

  use  Simulation_data
  use  RuntimeParameters_interface, ONLY: RuntimeParameters_get
  use  Logfile_interface,           ONLY: Logfile_stamp
  use  Driver_interface,            ONLY: Driver_abortFlash 

  use  sim_interface,               ONLY: sim_setBinomialCoefficients, &
                                          sim_setDerangements

  implicit none

#include "constants.h"
#include "Flash.h"

  call RuntimeParameters_get ('sim_errorFraction',            sim_errorFraction   )
  call RuntimeParameters_get ('sim_RungeKuttaMethod',         sim_RungeKuttaMethod)
  call RuntimeParameters_get ('sim_xLast',                    sim_xLast           )
  call RuntimeParameters_get ('sim_xStart',                   sim_xStart          )
  call RuntimeParameters_get ('sim_stepSize',                 sim_stepSize        )
  call RuntimeParameters_get ('sim_orderODE',                 sim_orderODE        )
!
!
!    ...Check parameters.
!
!
  if (sim_orderODE < 1) then
      call Driver_abortFlash ('[Simulation_init] ERROR: Binomial ODE order must be > 0 !')
  end if

  if (sim_xStart < 0.0) then
      call Driver_abortFlash ('[Simulation_init] ERROR: Starting x must be >= 0 !')
  end if

  if (sim_xLast < 0.0) then
      call Driver_abortFlash ('[Simulation_init] ERROR: Last x must be >= 0 !')
  end if

  if (sim_xLast < sim_xStart) then
      call Driver_abortFlash ('[Simulation_init] ERROR: Starting x > Last x !')
  end if

  if (sim_stepSize <= 0.0) then
      call Driver_abortFlash ('[Simulation_init] ERROR: Step size =< 0 !')
  end if
!
!
!    ...Allocate the necessary arrays and set the needed binomial coefficients
!       and the derangement numbers.
!
!
  allocate (sim_derangements   (0:sim_orderODE                  ))
  allocate (sim_binomialCoeffs (1:sim_orderODE+1, 1:sim_orderODE))

  call sim_setBinomialCoefficients ()
  call sim_setDerangements         ()
!
!
!    ...Ready!
!
!
  return
end subroutine Simulation_init
