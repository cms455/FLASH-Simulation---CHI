!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/DaviesWen/MagneticResistivity
!!
!! NAME
!!  MagneticResistivity
!!
!! SYNOPSIS
!!  call MagneticResistivity(real(in)    :: solnVec(NUNK_VARS),
!!                                     real(out)   :: resPar,
!!                            OPTIONAL,real(out)   :: resPerp,
!!                            OPTIONAL,real(out)   :: resCross)
!!
!! DESCRIPTION
!!
!! Computes the DaviesWen electron Magnetic Resistivities. Wrapper for local
!! API implementation.
!!
!!  Returns Magnetic Resistivity, parallel, perpendicular, and cross components.
!!
!! ARGUMENTS
!!
!!   solnVec  :   solution state, a vector from UNK with all variables
!!   resPar   :   parallel component of Magnetic Resistivity
!!   resPerp :    perpendicular component of Magnetic Resistivity
!!   resCross :   cross component of Magnetic Resistivity
!!
!!***

#include "Flash.h"
#include "constants.h"  

#ifdef FLASH_MULTISPECIES
#include "Multispecies.h"
#endif

subroutine MagneticResistivity(solnVec,resPar, resPerp, resCross)

  use res_interface, ONLY: res_davieswen

  implicit none

  real, intent(in)  :: solnVec(NUNK_VARS)
  real, intent(out) :: resPar
  real, OPTIONAL, intent(out) :: resPerp
  real, OPTIONAL, intent(out) :: resCross
  
  call res_davieswen(solnVec, resPar, resPerp, resCross)
  
end subroutine MagneticResistivity
