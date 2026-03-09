!!****ih* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere3Din2D/sim_interface
!!
!! NAME
!!
!!  sim_interface
!!
!! SYNOPSIS
!!
!!  use sim_interface
!!
!! DESCRIPTION
!!
!!  Interface for the current simulation.
!!
!!***

Module sim_interface

  interface
     subroutine sim_minmaxReduceOperation (v,w)
       real, intent (in)    :: v (1:2)
       real, intent (inout) :: w (1:2)
     end subroutine sim_minmaxReduceOperation
  end interface

end Module sim_interface
