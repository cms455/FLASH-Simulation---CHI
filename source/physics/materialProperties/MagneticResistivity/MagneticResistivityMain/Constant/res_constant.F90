!!****if* source/physics/materialProperties/MagneticResistivity/MagneticResistivityMain/Constant/res_constant
!!
!! NAME
!!  res_constant
!!
!! SYNOPSIS
!!  call res_constant(real(in)    :: solnVec(NUNK_VARS),
!!                   real(out)   :: resPar,
!!                   OPTIONAL,real(out) :: resPerp,
!!                   OPTIONAL,real(out) :: resCross)
!!
!! DESCRIPTION
!!
!! Constant resistivity, each component can be a different constant 
!!
!! ARGUMENTS
!!
!!***

#include "Flash.h"
#include "constants.h"

subroutine res_constant(solnVec,resPar, resPerp, resCross)

  use MagneticResistivity_data  
  implicit none

  real, intent(in)  :: solnVec(NUNK_VARS)
  real, intent(out) :: resPar
  real, OPTIONAL, intent(out) :: resPerp
  real, OPTIONAL, intent(out) :: resCross

  real :: units_scale
  
  resPar = res_constantParallel
  if (present(resPerp)) resPerp = res_constantPerpendicular
  if (present(resCross)) resCross = res_constantCross

  !! If res_Resistivity has been defined, use it for all resistivities
  if (res_Resistivity /= 0.) then
     resPar = res_Resistivity
     if (present(resPerp)) resPerp = res_Resistivity
     if (present(resCross)) resCross = res_Resistivity
  endif

  if (res_unit == "SI" .or. res_unit == "si" ) then
     units_scale = 1.e7/(4.*PI)
     resPar = resPar*units_scale
     if (present(resPerp)) resPerp = resPerp*units_scale
     if (present(resCross)) resCross = resCross*units_scale
  elseif (res_unit == "CGS" .or. res_unit == "cgs" ) then
     units_scale = res_const_c*res_const_c/(4.*PI)
     resPar = resPar*units_scale
     if (present(resPerp)) resPerp = resPerp*units_scale
     if (present(resCross)) resCross = resCross*units_scale
  end if
  
end subroutine res_constant
