!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere3Din2D/sim_initBlock2DCyl
!!
!! NAME
!!
!!  sim_initBlock2DCyl
!!
!! SYNOPSIS
!!
!!  sim_initBlock2DCyl (integer (in) :: blockID)
!!
!! DESCRIPTION
!!
!!  Initializes the data (density, species composition, boundary indicator) for a
!!  specified block needed to run the X-ray imaging unit test. Specific routine for
!!  2D cylindrical geometries.
!!
!! ARGUMENTS
!!
!!  blockID : The block ID number to be initialized
!!
!!***

subroutine sim_initBlock2DCyl (blockID)

  use Simulation_data,   ONLY : sim_centerR,                 &
                                sim_centerZ,                 &
                                sim_densityDomain,           &
                                sim_densitySphere,           &
                                sim_sphereRadius

  use Driver_interface,  ONLY : Driver_abortFlash

  use Grid_interface,    ONLY : Grid_getBlkIndexLimits, &
                                Grid_getCellCoords,     &
                                Grid_putPlaneData

  implicit none

#include "constants.h"
#include "Flash.h"

  integer, intent (in) :: blockID

  logical, save :: includeGuardCells = .false.

  logical  :: inside

  integer  :: i,j
  integer  :: imin,imax
  integer  :: jmin,jmax
  integer  :: nCellsR, nCellsZ

  real     :: rr, rz
  real     :: r1, r2, z1, z2

  integer, dimension (1:2) :: dataSize
  integer, dimension (1:3) :: startPosition

  integer, dimension (LOW:HIGH,MDIM) :: blkLimits
  integer, dimension (LOW:HIGH,MDIM) :: blkLimitsGC

  real, allocatable :: cellEdgesR                   (:)
  real, allocatable :: cellEdgesZ                   (:)
  real, allocatable :: dataBlockDens              (:,:)
  real, allocatable :: dataBlockBdry              (:,:)
  real, allocatable :: dataBlockMassFractionDOM   (:,:)
  real, allocatable :: dataBlockMassFractionSPHR  (:,:)
!
!
!    ...Loop over all cells in current block and initialize the cells with
!       the needed data.
!
!
  call Grid_getBlkIndexLimits (blockID,    &
                               blkLimits,  &
                               blkLimitsGC )

  imin = blkLimits (LOW ,IAXIS)
  imax = blkLimits (HIGH,IAXIS)
  jmin = blkLimits (LOW ,JAXIS)
  jmax = blkLimits (HIGH,JAXIS)

  nCellsR = imax - imin + 1
  nCellsZ = jmax - jmin + 1

  allocate (cellEdgesR                (nCellsR+1))
  allocate (cellEdgesZ                (nCellsZ+1))
  allocate (dataBlockDens             (1:nCellsR,1:nCellsZ))
  allocate (dataBlockBdry             (1:nCellsR,1:nCellsZ))
  allocate (dataBlockMassFractionDOM  (1:nCellsR,1:nCellsZ))
  allocate (dataBlockMassFractionSPHR (1:nCellsR,1:nCellsZ))

  call Grid_getCellCoords (IAXIS, blockID, FACES, includeGuardCells, cellEdgesR, nCellsR+1)
  call Grid_getCellCoords (JAXIS, blockID, FACES, includeGuardCells, cellEdgesZ, nCellsZ+1)
!
!
!    ...Calculate/store the block data as one plane.
!
!
  dataSize (1) = nCellsR
  dataSize (2) = nCellsZ

  startPosition (1) = 1
  startPosition (2) = 1
  startPosition (3) = 1  ! irrelevant

  do j = 1,nCellsZ

     z1 = cellEdgesZ (j)
     z2 = cellEdgesZ (j+1)
     rz  = 0.5 * (z1 + z2) - sim_centerZ       ! local radial axial component from domain center

     do i = 1,nCellsR

        r1 = cellEdgesR (i)
        r2 = cellEdgesR (i+1)
        rr  = 0.5 * (r1 + r2) - sim_centerR    ! local radial radial component from domain center

        inside = (rz * rz + rr * rr <= sim_sphereRadius * sim_sphereRadius)

        if (inside) then
            dataBlockBdry (i,j)             = -1.0                  ! non-boundary
            dataBlockDens (i,j)             = sim_densitySphere
            dataBlockMassFractionDOM  (i,j) = 0.0                   ! no domain material
            dataBlockMassFractionSPHR (i,j) = 1.0                   ! pure sphere material
        else
            dataBlockBdry (i,j)             = -1.0                  ! non-boundary
            dataBlockDens (i,j)             = sim_densityDomain
            dataBlockMassFractionDOM  (i,j) = 1.0                   ! pure domain material
            dataBlockMassFractionSPHR (i,j) = 0.0                   ! no sphere material
        end if

     end do
  end do
!
!
!    ...Store the block plane.
!
!
  call Grid_putPlaneData (blockID,       &
                          CENTER,        &
                          BDRY_VAR,      &
                          INTERIOR,      &
                          XYPLANE,       &
                          startPosition, &
                          dataBlockBdry, &
                          dataSize       )

  call Grid_putPlaneData (blockID,       &
                          CENTER,        &
                          DENS_VAR,      &
                          INTERIOR,      &
                          XYPLANE,       &
                          startPosition, &
                          dataBlockDens, &
                          dataSize       )

  call Grid_putPlaneData (blockID,                  &
                          CENTER,                   &
                          DOM_SPEC,                 &
                          INTERIOR,                 &
                          XYPLANE,                  &
                          startPosition,            &
                          dataBlockMassFractionDOM, &
                          dataSize                  )

  call Grid_putPlaneData (blockID,                   &
                          CENTER,                    &
                          SPHR_SPEC,                 &
                          INTERIOR,                  &
                          XYPLANE,                   &
                          startPosition,             &
                          dataBlockMassFractionSPHR, &
                          dataSize                   )
!
!
!    ...Deallocate the intermediate arrays.
!
!
  deallocate (cellEdgesR)
  deallocate (cellEdgesZ)
  deallocate (dataBlockBdry)
  deallocate (dataBlockDens)
  deallocate (dataBlockMassFractionDOM)
  deallocate (dataBlockMassFractionSPHR)
!
!
!    ...Ready!
!
!
  return
end subroutine sim_initBlock2DCyl
