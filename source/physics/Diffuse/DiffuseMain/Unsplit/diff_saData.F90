!!****if* source/physics/Diffuse/DiffuseMain/Unsplit/diff_saData
!!
!! NAME
!!
!!  diff_saData
!!
!! SYNOPSIS
!!  use diff_saData
!!
!! DESCRIPTION
!!
!!  Defines and stores local data for the Unsplit subunit of unit Diffuse.
!!  All the variables defined here should be initialized in diff_saInit() by calling
!!  RuntimeParameters_get subroutine or similar.
!!
!!  
!!***

#include "Flash.h"

Module diff_saData
  
  use Grid_interface, ONLY: GRID_PDE_BND_PERIODIC
  use gr_interfaceTypeDecl, ONLY: AllBlockRegions_t
  use Grid_parabolicProblem


  implicit none

#include "constants.h"

  logical, save :: updateDiffuse = .TRUE.
  integer, save :: diff_boundary = GRID_PDE_BND_PERIODIC

  real, save :: diff_scaleFactThermSaTempDiff, diff_scaleFactThermSaTime

  integer, save :: diff_eleDomainBC(6)
  integer, save :: diff_ionDomainBC(6)
  integer, save :: diff_magxDomainBC(6)
  integer, save :: diff_magyDomainBC(6)
  integer, save :: diff_magzDomainBC(6)

  real, save :: diff_thetaImplct
  real, save :: diff_ionThetaImplct

  logical, save :: diff_anisoCondForIon = .FALSE.

  logical, save :: diff_updEint

  real, save :: diff_xmax, diff_xmin

  integer, allocatable, save ::  diff_neghLevels(:,:,:,:) 

  type(parabolicProblemParms) :: diff_visc
  logical :: diff_viscUseAngularMomentum=.false.

end Module diff_saData
