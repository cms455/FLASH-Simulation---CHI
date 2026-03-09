Module Python_cInterface
    implicit none
    interface
        subroutine py_init()
                implicit none
        end subroutine py_init
    end interface
    interface
        subroutine py_finalize()
                implicit none
        end subroutine py_finalize
    end interface
end Module Python_cInterface

