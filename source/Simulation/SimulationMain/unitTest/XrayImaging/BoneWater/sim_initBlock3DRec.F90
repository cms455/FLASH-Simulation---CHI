!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/BoneWater/sim_initBlock3DRec
!!
!! NAME
!!
!!  sim_initBlock3DRec
!!
!! SYNOPSIS
!!
!!  sim_initBlock3DRec (integer (in) :: blockID)
!!
!! DESCRIPTION
!!
!!  Initializes the data (density, species composition, boundary indicator) for a
!!  specified block needed to run the X-ray imaging unit test. Specific routine for
!!  3D rectangular geometries.
!!
!! ARGUMENTS
!!
!!  blockID : The block ID number to be initialized
!!
!!***

subroutine sim_initBlock3DRec (blockID)

  use Simulation_data,   ONLY : sim_centerX,                 &
                                sim_centerY,                 &
                                sim_centerZ,                 &
                                sim_densityInside,           &
                                sim_densityOutside,          &
                                sim_doCube,                  &
                                sim_doSphere,                &
                                sim_objectRadius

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

  integer  :: i,j,k
  integer  :: imin,imax
  integer  :: jmin,jmax
  integer  :: kmin,kmax
  integer  :: nCellsX, nCellsY, nCellsZ

  real     :: rx, ry, rz
  real     :: x1, x2, y1, y2, z1, z2

  integer, dimension (1:2) :: dataSize
  integer, dimension (1:3) :: startPosition

  integer, dimension (LOW:HIGH,3) :: blkLimits
  integer, dimension (LOW:HIGH,3) :: blkLimitsGC

  real, allocatable :: cellEdgesX                  (:)
  real, allocatable :: cellEdgesY                  (:)
  real, allocatable :: cellEdgesZ                  (:)
  real, allocatable :: dataBlockDens             (:,:)
  real, allocatable :: dataBlockBdry             (:,:)
  real, allocatable :: dataBlockMassFractionH2O  (:,:)
  real, allocatable :: dataBlockMassFractionCAP  (:,:)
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
  kmin = blkLimits (LOW ,KAXIS)
  kmax = blkLimits (HIGH,KAXIS)

  nCellsX = imax - imin + 1
  nCellsY = jmax - jmin + 1
  nCellsZ = kmax - kmin + 1

  allocate (cellEdgesX               (nCellsX+1))
  allocate (cellEdgesY               (nCellsY+1))
  allocate (cellEdgesZ               (nCellsZ+1))
  allocate (dataBlockDens            (1:nCellsX,1:nCellsZ))
  allocate (dataBlockBdry            (1:nCellsX,1:nCellsZ))
  allocate (dataBlockMassFractionH2O (1:nCellsX,1:nCellsZ))
  allocate (dataBlockMassFractionCAP (1:nCellsX,1:nCellsZ))

  call Grid_getCellCoords (IAXIS, blockID, FACES, includeGuardCells, cellEdgesX, nCellsX+1)
  call Grid_getCellCoords (JAXIS, blockID, FACES, includeGuardCells, cellEdgesY, nCellsY+1)
  call Grid_getCellCoords (KAXIS, blockID, FACES, includeGuardCells, cellEdgesZ, nCellsZ+1)
!
!
!    ...Calculate/store the data planewise. Outer loop over all xz-planes.
!
!
  dataSize (1) = nCellsX
  dataSize (2) = nCellsZ

  do j = 1,nCellsY

     startPosition (1) = 1
     startPosition (2) = j
     startPosition (3) = 1

     y1 = cellEdgesY (j)
     y2 = cellEdgesY (j+1)
     ry  = 0.5 * (y1 + y2) - sim_centerY        ! local radial y-component from domain center

     do i = 1,nCellsX

        x1 = cellEdgesX (i)
        x2 = cellEdgesX (i+1)
        rx  = 0.5 * (x1 + x2) - sim_centerX     ! local radial x-component from domain center

        do k = 1,nCellsZ

           z1 = cellEdgesZ (k)
           z2 = cellEdgesZ (k+1)
           rz = 0.5 * (z1 + z2) - sim_centerZ   ! local radial z-component from center

           if (sim_doCube) then
               inside =      (abs (rx) <= sim_objectRadius) &
                       .and. (abs (ry) <= sim_objectRadius) &
                       .and. (abs (rz) <= sim_objectRadius)
           else if (sim_doSphere) then
               inside = sqrt (rx * rx + ry * ry + rz * rz) <= sim_objectRadius
           else
               call Driver_abortFlash ('[sim_initBlock3DRec] ERROR: No object (cube/sphere) specified!')
           end if

           if (inside) then
               dataBlockBdry (i,k)            = -1.0                  ! non-boundary
               dataBlockDens (i,k)            = sim_densityInside
               dataBlockMassFractionH2O (i,k) = 0.0                   ! no outside material
               dataBlockMassFractionCAP (i,k) = 1.0                   ! pure inside material
           else
               dataBlockBdry (i,k)            = -1.0                  ! non-boundary
               dataBlockDens (i,k)            = sim_densityOutside
               dataBlockMassFractionH2O (i,k) = 1.0                   ! pure outside material
               dataBlockMassFractionCAP (i,k) = 0.0                   ! no inside material
           end if

        end do
     end do
!
!
!    ...Store the current xz-plane.
!
!
     call Grid_putPlaneData (blockID,       &
                             CENTER,        &
                             BDRY_VAR,      &
                             INTERIOR,      &
                             XZPLANE,       &
                             startPosition, &
                             dataBlockBdry, &
                             dataSize       )

     call Grid_putPlaneData (blockID,       &
                             CENTER,        &
                             DENS_VAR,      &
                             INTERIOR,      &
                             XZPLANE,       &
                             startPosition, &
                             dataBlockDens, &
                             dataSize       )

     call Grid_putPlaneData (blockID,                  &
                             CENTER,                   &
                             H2O_SPEC,                 &
                             INTERIOR,                 &
                             XZPLANE,                  &
                             startPosition,            &
                             dataBlockMassFractionH2O, &
                             dataSize                  )

     call Grid_putPlaneData (blockID,                  &
                             CENTER,                   &
                             CAP_SPEC,                 &
                             INTERIOR,                 &
                             XZPLANE,                  &
                             startPosition,            &
                             dataBlockMassFractionCAP, &
                             dataSize                  )

  end do
!
!
!    ...Deallocate the intermediate arrays.
!
!
  deallocate (cellEdgesX)
  deallocate (cellEdgesY)
  deallocate (cellEdgesZ)
  deallocate (dataBlockBdry)
  deallocate (dataBlockDens)
  deallocate (dataBlockMassFractionH2O)
  deallocate (dataBlockMassFractionCAP)
!
!
!    ...Ready!
!
!
  return
end subroutine sim_initBlock3DRec
