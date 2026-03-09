!!****if* source/Simulation/SimulationMain/unitTest/RungeKutta/BinomialODE/Simulation_data
!!
!! NAME
!!
!!  Simulation_data
!!
!! SYNOPSIS
!!
!!  use Simulation_data 
!!
!! DESCRIPTION
!!
!!  Stores the local data for the Runge Kutta binomial ODE unit test.
!!  
!!***

Module Simulation_data

  implicit none

#include "constants.h"
#include "Flash.h"

  character (len = MAX_STRING_LENGTH), save :: sim_RungeKuttaMethod

  integer, save :: sim_orderODE

  real,    save :: sim_errorFraction
  real,    save :: sim_stepSize
  real,    save :: sim_xLast
  real,    save :: sim_xStart

  real, allocatable, save :: sim_derangements   (:)
  real, allocatable, save :: sim_binomialCoeffs (:,:)

end module Simulation_data
