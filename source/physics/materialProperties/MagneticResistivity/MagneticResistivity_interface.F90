!!****h* source/physics/materialProperties/MagneticResistivity/MagneticResistivity_interface
!!
!! NAME
!!  MagneticResistivity_interface
!!
!! SYNOPSIS
!!  MagneticResistivity_interface()
!!
!! DESCRIPTION
!!  This is the header file for the MagneticResistivity Unit that defines its
!!  public interfaces.
!!
!!***

module MagneticResistivity_interface

  implicit none

#include "Flash.h"

  interface
     subroutine MagneticResistivity_init()
        
     end subroutine MagneticResistivity_init
  end interface

  interface
     subroutine MagneticResistivity_finalize()
     end subroutine MagneticResistivity_finalize
  end interface
  
  interface MagneticResistivity
  
     subroutine MagneticResistivity(solnVec,resPar,resPerp,resCross)
       real, intent(in)  :: solnVec(NUNK_VARS)
       real, intent(out) :: resPar
       real, OPTIONAL, intent(out) :: resPerp
       real, OPTIONAL, intent(out) :: resCross
     end subroutine MagneticResistivity
 
  end interface
     
end module MagneticResistivity_interface
