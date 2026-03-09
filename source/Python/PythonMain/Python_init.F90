!!****f* source/Python/PythonMain/Python_init
!!
!! NAME
!!
!!  Python_init
!!
!!
!! SYNOPSIS
!!
!!  call Python_init()
!!  
!!
!! DESCRIPTION
!! 
!!  The main purpose of this routine is to start the python interpreter
!!  
!!  
subroutine Python_init()
        use Python_cInterface, ONLY: py_init

        implicit none

        call py_init()
        return
end subroutine Python_init


