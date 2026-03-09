!!****h* source/physics/materialProperties/Conductivity/Conductivity_interface
!! NAME
!!  Conductivity_interface
!!
!! SYNOPSIS
!!  USE Conductivity_interface, ONLY: Conductivity
!!
!! DESCRIPTION
!!  This is the interface module for the Conductivity Unit that defines its
!!  public interfaces.
!!***

#include "Flash.h"

module Conductivity_interface
  interface

     subroutine Conductivity_init()
     
     end subroutine Conductivity_init
  end interface

  interface
     subroutine Conductivity_finalize()
     end subroutine Conductivity_finalize
  end interface
  
  interface
     subroutine Conductivity(solnVec,isochoricCond,diffCoeff,component)

       real,    target,   intent(IN) :: solnVec(NUNK_VARS)
       real,    OPTIONAL, intent(OUT)  :: diffCoeff(3)
       real,    OPTIONAL, intent(OUT)  :: isochoricCond(3)
       integer, OPTIONAL, intent(IN) :: component

     end subroutine Conductivity
  end interface

  interface
     subroutine Cond_unitTest(fileUnit, perfect)
      integer, intent(in)         :: fileUnit
      logical, intent(inout)      :: perfect
     end subroutine Cond_unitTest
  end interface


end module Conductivity_interface
