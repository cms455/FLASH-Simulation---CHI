!!****if* source/physics/materialProperties/Viscosity/ViscosityMain/SpitzerHighZ/Viscosity_fullState
!!
!! NAME
!!  Viscosity_fullState
!!
!! SYNOPSIS
!!  call Viscosity_fullState(real(in)    :: solnVec(NUNK_VARS),
!!                     OPTIONAL,real(out)   :: isochoricVisc,
!!                     OPTIONAL,real(out)   :: diffCoeff,
!!                     OPTIONAL,integer(in) :: component)
!!
!! DESCRIPTION
!!
!! Just returns on Visc the values from Viscosity call.
!!
!! ARGUMENTS
!!
!!***

#include "Flash.h"
#include "constants.h"  
#include "Eos.h"


subroutine Viscosity_fullState(solnVec,viscDynamic,viscKinematic,component)

  use Viscosity_interface, ONLY: Viscosity  
  implicit none

  real,    target,   intent(IN) :: solnVec(NUNK_VARS)
  real,    OPTIONAL, intent(OUT)  :: viscDynamic
  real,    OPTIONAL, intent(OUT)  :: viscKinematic
  integer, OPTIONAL, intent(IN) :: component

  !Stub
  viscDynamic = 0
  viscKinematic = 0
  if(present(viscDynamic)) viscDynamic = 0
  if(present(viscKinematic)) viscKinematic = 0

#if defined(TEMP_VAR) && defined(DENS_VAR) 
  call Viscosity(solnVec(TEMP_VAR),solnVec(DENS_VAR), &
       solnVec(SPECIES_BEGIN:SPECIES_END),viscDynamic,viscKinematic)
#endif

end subroutine Viscosity_fullState
