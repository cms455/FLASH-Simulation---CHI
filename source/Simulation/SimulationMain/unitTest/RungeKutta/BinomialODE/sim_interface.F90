!!****ih* source/Simulation/SimulationMain/unitTest/RungeKutta/BinomialODE/sim_interface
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
!!  The interface for the current simulation unit.
!!
!!***

Module sim_interface

  interface
    function sim_ODEfunction (t,y)
      real, intent (in) :: t
      real, intent (in) :: y (:)
      real              :: sim_ODEfunction (1:size (y))
    end function sim_ODEfunction
  end interface

  interface
    subroutine sim_setBinomialCoefficients ()
    end subroutine sim_setBinomialCoefficients
  end interface

  interface
    subroutine sim_setDerangements ()
    end subroutine sim_setDerangements
  end interface

end Module sim_interface
