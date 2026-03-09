!!****f* source/physics/materialProperties/Conductivity/Conductivity
!!
!! NAME
!!  Conductivity
!!
!! SYNOPSIS
!!  call Conductivity(real(in)    :: solnVec(NUNK_VARS),
!!           OPTIONAL,real(out)   :: isochoricCond(3),
!!           OPTIONAL,real(out)   :: diffCoeff(3),
!!           OPTIONAL,integer(in) :: component)
!!
!! DESCRIPTION
!!
!!  Returns thermal conductivity and/or diffusivity coefficients.
!!
!! ARGUMENTS
!!
!!   solnVec  :   solution state, a vector from UNK with all variables
!!   isochoricCond  :   isochoric conductivities (parallel, perpendicular, cross)
!!   diffCoeff :   diffusion coefficients ( = isochoricCond/(rho*cv))
!!   component  :   In 3T applications, select component for which conductivity
!!                  and diffusivity are requested, 1 for ions, 2 for electrons, 
!!                  3 for radiation.
!!
!!
!!
!!***

#include "Flash.h"
#include "constants.h"

subroutine Conductivity(solnVec,isochoricCond,diffCoeff,component)

  implicit none

  real,    target,   intent(IN) :: solnVec(NUNK_VARS)
  real,    OPTIONAL, intent(OUT)  :: diffCoeff(3)
  real,    OPTIONAL, intent(OUT)  :: isochoricCond(3)
  integer, OPTIONAL, intent(IN) :: component

  real :: isochoricCondLoc(3), diffCoeffLoc(3)
  real :: condLoc, diffLoc
  integer :: componentLoc, tempToUse
  logical :: useTion, useTele
  real, pointer, dimension(:) :: solnVecLoc

  !! Stub
  if(present(isochoricCond)) isochoricCond(:) = 0.
  if(present(diffCoeff)) diffCoeff(:) = 0.

end subroutine Conductivity
