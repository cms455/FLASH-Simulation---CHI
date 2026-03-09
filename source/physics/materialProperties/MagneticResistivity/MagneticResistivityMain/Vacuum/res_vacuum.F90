!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/Vacuum/res_vacuum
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
!! Check vacuum thresholds
!!
!! ARGUMENTS
!!
!!***

subroutine res_vacuum(solnVec,resPar, resPerp, resCross)
  
  use MagneticResistivity_data

#include "Flash.h"
#include "constants.h"
  
  implicit none

  real, intent(inout)  :: solnVec(NUNK_VARS)
  real, intent(inout) :: resPar
  real, OPTIONAL, intent(inout) :: resPerp
  real, OPTIONAL, intent(inout) :: resCross
  real :: smol

  smol = 1e-15

  if (.not. res_useVac) then
     return
  endif
  
  select case (res_vac_vacuumModel)
  case("dens")
     call vac_dens(solnVec, resPar, resPerp, resCross)
  end select

  ! Resistivity sanity check
  resPar = max(resPar, smol) ! Make sure no negative resistivities
  resPar = min(resPar, res_vacRes) ! Nothing more resistive than vacuum
  if (present(resPerp)) then
     resPerp = max(resPerp, smol)
     resPerp = min(resPerp, res_vacRes)
  end if
  if (present(resCross)) then
     resCross = max(resCross, smol)
     resCross = min(resCross, res_vacRes)
  end if
     
contains
  subroutine vac_dens(solnVec,resPar, resPerp, resCross)
    use MagneticResistivity_data

#include "Flash.h"
#include "constants.h"
  
    implicit none
    
    real, intent(inout)  :: solnVec(NUNK_VARS)
    real, intent(inout) :: resPar
    real, OPTIONAL, intent(out) :: resPerp
    real, OPTIONAL, intent(out) :: resCross

    if (solnVec(DENS_VAR) < res_vacDens) then
       resPar = res_vacRes
       ! Anisotropic terms
       if (present(resPerp)) resPerp = resPar
       if (present(resCross)) resCross = resCross
    endif
  end subroutine vac_dens

end subroutine res_vacuum

