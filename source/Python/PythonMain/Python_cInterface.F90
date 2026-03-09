Module Python_cInterface
    implicit none
    interface
        subroutine py_init() bind(C,name='py_init')
                use, intrinsic :: iso_c_binding
                implicit none
        end subroutine py_init
    end interface
    interface
        subroutine py_finalize() bind(C,name='py_finalize')
                use, intrinsic :: iso_c_binding
                implicit none
        end subroutine py_finalize
    end interface
end Module Python_cInterface

