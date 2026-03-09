!!****if* source/physics/materialProperties/Opacity/OpacityMain/Zeldovich/Opacity
!!
!! NAME
!!  Opacity
!!
!! SYNOPSIS
!!  call Opacity(real(in)  :: soln
!!               real(in)  :: ngrp
!!               real(out) :: opacityAbsorption,
!!               real(out) :: opacityEmission,
!!               real(out) :: opacityTransport )
!!
!! DESCRIPTION
!!
!!  Computes absorption, emission and transport opacities for a
!!  particular zone. In this case the opacities are all
!!  calculated via analytical equations from Zel'Dovich 2002 book:
!!  "Physics of shock waves and high-temperature hydrodynamic phenomena"
!!
!! ARGUMENTS
!!
!!   soln : The solution vector for the cell
!!   ngrp : The group number
!!
!!   opacityAbsorption : the absorption opacity (in 1/cm)
!!
!!   opacityEmission   : the emission opacity (in 1/cm)
!!
!!   opacityTransport  : the transport opacity which is used to compute the
!!                       diffusion coefficient (in 1/cm)
!!
!!***
subroutine Opacity(soln, ngrp, opacityAbsorption, opacityEmission, opacityTransport)
  use Opacity_data, ONLY: op_useOpacity
  use Eos_interface, ONLY: Eos_getAbarZbar
  implicit none
 
#include "Flash.h"

  real, intent(in), dimension(:) :: soln
  integer, intent(in) :: ngrp
  real, intent(out) :: opacityAbsorption
  real, intent(out) :: opacityEmission
  real, intent(out) :: opacityTransport

  real :: abar, zbar, rho, tele_keV
!
!
!   ...Check, if opacities need to be evaluated at all.
!
!
  if (.not.op_useOpacity) then
     opacityAbsorption = 0.0
     opacityEmission   = 0.0
     opacityTransport  = 0.0
     return
  end if
!

  call Eos_getAbarZbar(solnVec=soln,abar=abar,zbar=zbar)
  rho = soln(DENS_VAR)
#ifdef TELE_VAR
  tele_keV = max(soln(TELE_VAR)/11604.5221/1000., 0.001)
#else
  tele_keV = max(soln(TEMP_VAR)/11604.5221/1000., 0.001)
#endif  

  opacityAbsorption = 0.43*zbar**3*rho**2/(abar**2*tele_keV**3.5)
  opacityEmission   = opacityAbsorption
  opacityTransport  = 0.014*zbar**3*rho**2/(abar**2*tele_keV**3.5)
  return
end subroutine Opacity

