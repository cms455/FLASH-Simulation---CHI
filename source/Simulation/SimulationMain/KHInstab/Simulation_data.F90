!!****if* source/Simulation/SimulationMain/RHD_Riemann2D/Simulation_data
!!
!! NAME
!!  Simulation_data
!!
!! SYNOPSIS
!!
!!  use Simulation_data
!!
!! DESCRIPTION
!!
!!  Store the simulation data for the Sod problem
!!
!! ARGUMENTS
!!
!!  None
!!
!!***

module Simulation_data

  implicit none

  real, save :: sim_dens1, sim_velx1, sim_vely1, sim_pres1
  real, save :: sim_dens2, sim_velx2, sim_vely2, sim_pres2
  real, save :: sim_dens3, sim_velx3, sim_vely3, sim_pres3
  real, save :: sim_dens4, sim_velx4, sim_vely4, sim_pres4

  real, save :: sim_gamma, sim_smallP, sim_smallX, sim_x0, sim_y0
  logical, save :: sim_gCell

  integer, save :: sim_meshMe
end module Simulation_data


