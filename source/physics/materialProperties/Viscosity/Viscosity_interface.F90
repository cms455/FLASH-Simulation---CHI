!!****h* source/physics/materialProperties/Viscosity/Viscosity_interface
!!
!! NAME    
!!   Viscosity_interface
!!
!! SYNOPSIS
!!  use Viscosity_interface, ONLY : Viscosity
!!
!! DESCRIPTION
!! This is the header file for the Viscosity Unit that defines its
!! public interfaces.
!!
!!***

module Viscosity_interface

  implicit none

#include "Flash.h"
  
  interface
     subroutine Viscosity_init()
        
     end subroutine Viscosity_init
  end interface

  interface
     subroutine Viscosity_finalize()
     end subroutine Viscosity_finalize
  end interface
  

interface Viscosity

     subroutine Viscosity(xtemp,xden,massfrac,viscDynamic,viscKinematic)
       real,INTENT(in)    :: xtemp
       real,INTENT(in)    :: xden
       real,INTENT(in)    :: massfrac(NSPECIES)
       real,INTENT(out)   :: viscDynamic, viscKinematic
     end subroutine Viscosity

     subroutine Viscosity_fullState(solnVec,viscDynamic,viscKinematic,component)
       real,    target,   intent(IN) :: solnVec(NUNK_VARS)
       real,    OPTIONAL, intent(OUT)  :: viscDynamic
       real,    OPTIONAL, intent(OUT)  :: viscKinematic
       integer, OPTIONAL, intent(IN) :: component
     end subroutine Viscosity_fullState

 
  end interface

  
end module Viscosity_interface
