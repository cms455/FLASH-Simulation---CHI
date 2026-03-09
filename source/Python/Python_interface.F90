!!****h* source/Python/Python_interface
!!
!! NAME
!!  Python_interface
!!
!! SYNOPSIS
!!
!!  use  Python_interface
!!
!! DESCRIPTION
!!
!! This is the header file for the Python module
!! that defines its public interfaces.
!!***
Module Python_interface

    implicit none

    interface
        subroutine Python_init()
                implicit none
        end subroutine Python_init
    end interface

    interface
        subroutine Python_finalize()
                implicit none
        end subroutine Python_finalize
    end interface


end Module Python_interface
