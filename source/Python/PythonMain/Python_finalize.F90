!!****f* source/Python/Python_finalize
!!
!! NAME
!!
!!  Python_finalize
!!
!!
!! SYNOPSIS
!!
!!  call Python_finalize()
!!  
!!
!! DESCRIPTION
!! 
!!  The main purpose of this routine is to stop the python interpreter
!!  
!!  
subroutine Python_finalize()
    use Python_cInterface, ONLY: py_finalize
    implicit none
    call py_finalize()
    return
end subroutine Python_finalize


