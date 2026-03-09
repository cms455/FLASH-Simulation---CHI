!!****ih* source/physics/MaterialProperties/MagneticResistivity/localAPI/res_interface
!!
!! NAME
!!     res_interface
!!
!! SYNOPSIS
!!     res_interface
!!
!! DESCRIPTION
!!
!! This is an interface module for internal use of
!! the magnetic resistivity unit
!!
!!***
module res_interface
  implicit none
#include "Eos.h"
#include "Flash.h"
  interface
     subroutine res_constant(solnVec,resPar, resPerp, resCross)
       implicit none
       real, intent(in)  :: solnVec(NUNK_VARS)
       real, intent(out) :: resPar
       real, OPTIONAL, intent(out) :: resPerp
       real, OPTIONAL, intent(out) :: resCross

     end subroutine res_constant
  end interface
  interface
     subroutine res_constant_init
       implicit none
     end subroutine res_constant_init
  end interface
  interface
     subroutine res_spitzerhighz(solnVec,resPar, resPerp, resCross)
       implicit none
       real, intent(in)  :: solnVec(NUNK_VARS)
       real, intent(out) :: resPar
       real, OPTIONAL, intent(out) :: resPerp
       real, OPTIONAL, intent(out) :: resCross

     end subroutine res_spitzerhighz
  end interface
  interface
     subroutine res_spitzerhighz_init()
       implicit none
     end subroutine res_spitzerhighz_init
  end interface
  interface
     subroutine res_davieswen(solnVec,resPar, resPerp, resCross)
       implicit none
       real, intent(in)  :: solnVec(NUNK_VARS)
       real, intent(out) :: resPar
       real, OPTIONAL, intent(out) :: resPerp
       real, OPTIONAL, intent(out) :: resCross

     end subroutine res_davieswen
  end interface
  interface
     subroutine res_davieswen_init()
       implicit none
     end subroutine res_davieswen_init
  end interface
  interface
     subroutine res_multitype(solnVec,resPar, resPerp, resCross)
       implicit none
       real, intent(in)  :: solnVec(NUNK_VARS)
       real, intent(out) :: resPar
       real, OPTIONAL, intent(out) :: resPerp
       real, OPTIONAL, intent(out) :: resCross

     end subroutine res_multitype
  end interface
  interface
     subroutine res_multitype_init()
       implicit none
     end subroutine res_multitype_init
  end interface
  interface
     subroutine res_vacuum(solnVec,resPar, resPerp, resCross)
       implicit none
       real, intent(in)  :: solnVec(NUNK_VARS)
       real, intent(inout) :: resPar
       real, OPTIONAL, intent(inout) :: resPerp
       real, OPTIONAL, intent(inout) :: resCross
     end subroutine res_vacuum
  end interface
  interface
     subroutine res_vacuum_init()
       implicit none
     end subroutine res_vacuum_init
  end interface
end module res_interface
