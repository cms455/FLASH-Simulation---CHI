!!****if* source/Simulation/SimulationMain/python/Simulation_adjustEvolution
!!
!! NAME
!!
!!  Simulation_adjustEvolution
!!
!!
!! SYNOPSIS
!!
!!  Simulation_adjustEvolution() 
!!                       
!!
!!
!!
!! DESCRIPTION
!!
!! wrapper to call the cpp sim_adjustEvolution, that embeds the python version of the routine
subroutine Simulation_adjustEvolution()
        use Simulation_cInterface, ONLY: sim_adjustEvolution

        implicit none

        call sim_adjustEvolution()
        return

end subroutine Simulation_adjustEvolution

