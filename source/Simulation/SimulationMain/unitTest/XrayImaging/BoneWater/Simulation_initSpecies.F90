!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/BoneWater/Simulation_initSpecies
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
!!  here: 1) Water H2O and 2) Bone material CAP, as Calcium Phosphate salt hydroxyapatite
!!  Ca10(PO4)6(OH)2.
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
!    ...Set up water species first.
!
!
  Avalues    (1) =  1.0        ! Hydrogen
  Avalues    (2) = 16.0        ! Oxygen
  Zvalues    (1) =  1          ! Hydrogen
  Zvalues    (2) =  8          ! Oxygen
  NFractions (1) =  2.0 / 3.0  ! Two parts Hydrogen
  NFractions (2) =  1.0 / 3.0  ! One part Oxygen

  call Multispecies_setProperty (H2O_SPEC, MS_NUMELEMS,    2)
  call Multispecies_setProperty (H2O_SPEC, MS_AELEMS,      Avalues)
  call Multispecies_setProperty (H2O_SPEC, MS_ZELEMS,      Zvalues)
  call Multispecies_setProperty (H2O_SPEC, MS_FRACTIONS,   NFractions)
!
!
!    ...Set up bone material species next.
!
!
  Avalues    (1) =  1.0         ! Hydrogen
  Avalues    (2) = 16.0         ! Oxygen
  Avalues    (3) = 31.0         ! Phosphorus
  Avalues    (4) = 40.0         ! Calcium
  Zvalues    (1) =  1           ! Hydrogen
  Zvalues    (2) =  8           ! Oxygen
  Zvalues    (3) =  15          ! Phosphorus
  Zvalues    (4) =  20          ! Calcium
  NFractions (1) =  2.0 / 44.0  ! Two parts Hydrogen
  NFractions (2) = 26.0 / 44.0  ! Twentysix parts Oxygen
  NFractions (3) =  6.0 / 44.0  ! Six parts Phosphorus
  NFractions (4) = 10.0 / 44.0  ! Ten parts Calcium

  call Multispecies_setProperty (CAP_SPEC, MS_NUMELEMS,    4)
  call Multispecies_setProperty (CAP_SPEC, MS_AELEMS,      Avalues)
  call Multispecies_setProperty (CAP_SPEC, MS_ZELEMS,      Zvalues)
  call Multispecies_setProperty (CAP_SPEC, MS_FRACTIONS,   NFractions)
!
!
!    ...Ready!
!
!
  return
end subroutine Simulation_initSpecies
