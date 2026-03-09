!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/Multtype/res_multitype
!!
!! NAME
!!  res_multitype
!!
!! SYNOPSIS
!!  call res_multitype(real(in)    :: solnVec(NUNK_VARS),
!!                    real(out)   :: resPar,
!!             OPTIONAL,real(out) :: resPerp,
!!             OPTIONAL,real(out) :: resCross)
!!
!! DESCRIPTION
!!
!! Interface for multiple magnetic resistivity models.
!!
!! Single species mode: choose from flash.par which model to use
!!
!! Multispecies mode: NOT IMPLEMENTED YET
!!
!! ARGUMENTS
!!
!!***

subroutine res_multitype(solnVec,resPar, resPerp, resCross)
  
  use MagneticResistivity_data  
  use res_interface, ONLY: res_constant, res_SpitzerHighZ, res_DaviesWen, &
      res_vacuum
  use Driver_interface,ONLY: Driver_abortFlash
  

#include "Flash.h"
#include "constants.h"
#include "magres.h"
  
  implicit none

  real, intent(in)  :: solnVec(NUNK_VARS)
  real, intent(out) :: resPar
  real, OPTIONAL, intent(out) :: resPerp
  real, OPTIONAL, intent(out) :: resCross

  ! Fetch the material resistivity
  select case (res_mt_materialModel)
  case(CONSTANT)
     call res_constant(solnVec, resPar, resPerp, resCross)
  case(SPITZERHIGHZ)
     call res_SpitzerHighZ(solnVec, resPar, resPerp, resCross)
  case(DAVIESWEN)
     call res_DaviesWen(solnVec, resPar, resPerp, resCross)
  case DEFAULT
     call Driver_abortFlash("[res_multitype] ERROR: res_mt_materialModel not recognized")
  end select
  
  ! Calculate vacuum tresholds
  call res_vacuum(solnVec, resPar, resPerp, resCross)
  
    
end subroutine res_multitype

