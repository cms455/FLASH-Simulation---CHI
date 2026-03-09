!!****if* source/simulation/simulationMain/magnetoHD/AlWire/res_constant.F90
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
!! Customized for AlWire: implement a custom, spatially-dependent resistivity
!! for probtype 2.
!!
!! ARGUMENTS
!!
!!***

#include "Flash.h"
#include "constants.h"

subroutine res_constant(solnVec,resPar, resPerp, resCross)

  use MagneticResistivity_data  
  use Driver_interface, ONLY : Driver_abortFlash
  use Simulation_data, ONLY : sim_probType

  implicit none

  real, intent(in)  :: solnVec(NUNK_VARS)
  real, intent(out) :: resPar
  real, OPTIONAL, intent(out) :: resPerp
  real, OPTIONAL, intent(out) :: resCross

  real :: units_scale
  real :: rZone


   if (sim_probType .eq. 1) then
     
      resPar = res_Resistivity

   else if (sim_probType .eq. 2) then

#ifdef XCTR_VAR
      rZone = solnVec(XCTR_VAR)
#else
      call Driver_abortFlash("Must define XCTR variable for this problem.")
#endif

      resPar = res_Resistivity*rZone**2.

   else

      call Driver_abortFlash("Unrecognized sim_probType. Valid options: 1, 2")
   
end if


   ! Ignore anisotropic effects
   if (present(resPerp)) resPerp = resPar
   if (present(resCross)) resCross = resPar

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
