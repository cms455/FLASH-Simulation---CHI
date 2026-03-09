Module Simulation_cInterface
    implicit none
    interface
        subroutine sim_initBlock(blockID) bind(C,name="sim_initBlock")
                use iso_c_binding
                implicit none
                integer(c_int), value :: blockID
        end subroutine sim_initBlock
    end interface
    interface
        subroutine sim_init() bind(C,name="sim_init")
                use iso_c_binding
                implicit none
        end subroutine sim_init
    end interface
    interface
        subroutine sim_adjustEvolution() bind(C,name="sim_adjustEvolution")
                use iso_c_binding
                implicit none
        end subroutine sim_adjustEvolution
    end interface
    interface
        subroutine sim_finalize() bind(C,name="sim_finalize")
                use iso_c_binding
                implicit none
        end subroutine sim_finalize
    end interface

end Module Simulation_cInterface
