!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere3Din2D/Simulation_initSpecies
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
!!  This routine initializes the species and species values needed for a X-ray imaging
!!  unit test. This routine is called from Multispecies_init. Two species are initialized
!!  here: 1) Domain material DOM and 2) Sphere material SPHR. Both are pure elements.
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
!    ...Set up domain species first.
!
!
  Avalues    (1) =  1.0        ! Hydrogen
  Zvalues    (1) =  1          ! Hydrogen
  NFractions (1) =  1.0        ! Pure Hydrogen

  call Multispecies_setProperty (DOM_SPEC, MS_NUMELEMS,    1)
  call Multispecies_setProperty (DOM_SPEC, MS_AELEMS,      Avalues)
  call Multispecies_setProperty (DOM_SPEC, MS_ZELEMS,      Zvalues)
  call Multispecies_setProperty (DOM_SPEC, MS_FRACTIONS,   NFractions)
!
!
!    ...Set up sphere species next.
!
!
  Avalues    (1) = 56.0         ! Iron
  Zvalues    (1) = 26           ! Iron
  NFractions (1) =  1.0         ! Pure Iron

  call Multispecies_setProperty (SPHR_SPEC, MS_NUMELEMS,    1)
  call Multispecies_setProperty (SPHR_SPEC, MS_AELEMS,      Avalues)
  call Multispecies_setProperty (SPHR_SPEC, MS_ZELEMS,      Zvalues)
  call Multispecies_setProperty (SPHR_SPEC, MS_FRACTIONS,   NFractions)
!
!
!    ...Ready!
!
!
  return
end subroutine Simulation_initSpecies
