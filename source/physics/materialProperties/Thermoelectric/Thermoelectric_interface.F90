!!****h* source/physics/materialProperties/Thermoelectric/Thermoelectric_interface
!!
!! NAME
!!  Thermoelectric_interface
!!
!! SYNOPSIS
!!  Thermoelectric_interface()
!!
!! DESCRIPTION
!!  This is the header file for the Thermoelectric Unit that defines its
!!  public interfaces.
!!
!!***

module Thermoelectric_interface

  implicit none

#include "Flash.h"

  interface
     subroutine Thermoelectric_init()
        
     end subroutine Thermoelectric_init
  end interface

  interface
     subroutine Thermoelectric_finalize()
     end subroutine Thermoelectric_finalize
  end interface
  
  interface Thermoelectric
  
     subroutine Thermoelectric(temp,dens,xn,betaPar,betaPerp,betaCross,betaNew)
       real, intent(IN)  :: temp, dens
       real, intent(IN), dimension(NSPECIES)  :: xn
       real, OPTIONAL, intent(OUT) :: betaPar
       real, OPTIONAL, intent(OUT) :: betaPerp
       real, OPTIONAL, intent(OUT) :: betaCross
       real, OPTIONAL, intent(OUT) :: betaNew
     end subroutine Thermoelectric

     subroutine Thermoelectric_fullState(solnVec,betaPar,betaPerp,betaCross,betaNew)
       real, intent(in)  :: solnVec(NUNK_VARS)
       real, OPTIONAL, intent(OUT) :: betaPar
       real, OPTIONAL, intent(OUT) :: betaPerp
       real, OPTIONAL, intent(OUT) :: betaCross
       real, OPTIONAL, intent(OUT) :: betaNew
     end subroutine Thermoelectric_fullState

 
  end interface

     
end module Thermoelectric_interface
