!!****h* source/physics/sourceTerms/Circuit/Circuit_interface
!!
!! NAME
!!  Circuit_interface
!!
!! SYNOPSIS
!!   use Circuit_interface,ONLY: Circuit, Circuit_init
!!
!! DESCRIPTION
!! This is the header file for the circuit module that defines its
!! public interfaces.
!!
!!***

Module Circuit_interface

  interface
    subroutine Circuit(dt,dtOld,stime)
      real, INTENT(in) :: dt, dtOld, stime
    end subroutine Circuit
  end interface


  interface
    subroutine Circuit_init()
    end subroutine Circuit_init
  end interface

  interface
     subroutine Circuit_getCurrent(IloadOld, IloadNew)
           real, intent(OUT) :: IloadOld, IloadNew
     end subroutine Circuit_getCurrent
  end interface


  interface
     subroutine Circuit_sendOutputData()
       implicit none
     end subroutine Circuit_sendOutputData
  end interface

end Module Circuit_interface
