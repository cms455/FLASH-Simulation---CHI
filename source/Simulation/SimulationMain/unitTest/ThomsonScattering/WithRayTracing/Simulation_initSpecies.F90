!!****if* source/Simulation/SimulationMain/unitTest/ThomsonScattering/WithRayTracing/Simulation_initSpecies
!!
!! NAME
!!
!!  Simulation_initSpecies
!!
!! SYNOPSIS
!!
!!  Simulation_initSpecies ()
!!
!! DESCRIPTION
!!
!!  This routine initializes the species and species values needed for a Thomson scattering
!!  unit test. This routine is called from Multispecies_init. Two species are initialized
!!  here: 1) Pure aluminium as TSM (Thomson Scattering Material) and 2) Pure hydrogen as
!!  surrounding material SUR.
!!
!!***

subroutine Simulation_initSpecies ()

  use Multispecies_interface, ONLY : Multispecies_setProperty

  implicit none

#include "Flash.h"
#include "Multispecies.h"

  integer :: Zvalues    (1:MS_MAXELEMS)

  real    :: Avalues    (1:MS_MAXELEMS)
  real    :: NFractions (1:MS_MAXELEMS)
!
!
!    ...Set up TSM species first (pure aluminium).
!
!
  Avalues    (1) = 26.98       ! Aluminium
  Zvalues    (1) = 13          ! Aluminium
  NFractions (1) =  1.0        ! pure element

  call Multispecies_setProperty (TSM_SPEC, A,              26.98)
  call Multispecies_setProperty (TSM_SPEC, Z,              13.00)
  call Multispecies_setProperty (TSM_SPEC, MS_NUMELEMS,    1)
  call Multispecies_setProperty (TSM_SPEC, MS_AELEMS,      Avalues)
  call Multispecies_setProperty (TSM_SPEC, MS_ZELEMS,      Zvalues)
  call Multispecies_setProperty (TSM_SPEC, MS_FRACTIONS,   NFractions)
!
!
!    ...Set up SUR species first (pure hydrogen).
!
!
  Avalues    (1) = 1.008       ! Hydrogen
  Zvalues    (1) = 1           ! Hydrogen
  NFractions (1) =  1.0        ! pure element

  call Multispecies_setProperty (SUR_SPEC, A,              1.008)
  call Multispecies_setProperty (SUR_SPEC, Z,              1.000)
  call Multispecies_setProperty (SUR_SPEC, MS_NUMELEMS,    1)
  call Multispecies_setProperty (SUR_SPEC, MS_AELEMS,      Avalues)
  call Multispecies_setProperty (SUR_SPEC, MS_ZELEMS,      Zvalues)
  call Multispecies_setProperty (SUR_SPEC, MS_FRACTIONS,   NFractions)
!
!
!    ...Ready!
!
!
  return
end subroutine Simulation_initSpecies
