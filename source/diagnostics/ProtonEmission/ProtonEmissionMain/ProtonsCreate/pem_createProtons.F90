!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonsCreate/pem_createProtons
!!
!! NAME
!!
!!  pem_createProtons
!!
!! SYNOPSIS
!!
!!  call pem_createProtons (integer, intent (in)    :: blockCount, 
!!                          integer, intent (in)    :: blockList (:),
!!                          real,    intent (in)    :: timeStep,
!!                          logical, intent (in)    :: countOnly,
!!                          logical, intent (inout) :: emissionInitiate,
!!                          logical, intent (inout) :: emissionIncomplete)
!!
!! DESCRIPTION
!!
!!  Generates emission protons inside the domain and places them in their initial blocks.
!!  This routine calls the appropriate subroutines according to the domain grid geometry
!!  specified. Currently only 3D cartesian geometries are allowed.
!!
!! ARGUMENTS
!!
!!  blockCount         : Number of blocks on current processor
!!  blockList          : All block ID numbers
!!  timeStep           : The current time step duration
!!  countOnly          : Should the protons only be counted and not created?
!!  emissionInitiate   : Is true, if the emission process starts
!!  emissionIncomplete : If true, the emission process is not done yet
!!
!!***

subroutine pem_createProtons (blockCount,                  &
                              blockList,                   &
                              timeStep,                    &
                              countOnly,                   &
                                         emissionInitiate, &
                                         emissionIncomplete)

  use Driver_interface,     ONLY : Driver_abortFlash

  use pem_interface,        ONLY : pem_createProtons3DRec

  use ProtonEmission_data,  ONLY : pem_gridGeometry,           &
                                   pem_protonCount,            &
                                   pem_protons,                &
                                   pem_protonsOnBlockBoundary

  implicit none

#include "ProtonEmission.h"

  integer, intent (in)    :: blockCount
  integer, intent (in)    :: blockList (1:blockCount)
  real,    intent (in)    :: timeStep
  logical, intent (in)    :: countOnly
  logical, intent (inout) :: emissionInitiate
  logical, intent (inout) :: emissionIncomplete
!
!
!     ...Initialize the protons count.
!
!
  pem_protonCount = 0
!
!
!     ...Select the appropriate subroutine.
!
!
  select case (pem_gridGeometry)

    case (GRID_3DCARTESIAN)

      call pem_createProtons3DRec (blockCount,                   &
                                   blockList,                    &
                                   timeStep,                     &
                                   countOnly,                    &
                                               emissionInitiate, &
                                               emissionIncomplete)

    case default
      call Driver_abortFlash ('[pem_createProtons] ERROR: unsupported/unknown geometry')

  end select
!
!
!     ...Since all protons at this stage have only been counted or just been emitted
!        (and are thus all located at the centers of cells in blocks), they are not on
!        block boundaries.
!
!
  pem_protonsOnBlockBoundary = .false.
!
!
!    ...Ready!
!
!
  return
end subroutine pem_createProtons
