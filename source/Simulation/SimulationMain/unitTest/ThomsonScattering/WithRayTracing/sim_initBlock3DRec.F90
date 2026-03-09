!!****if* source/Simulation/SimulationMain/unitTest/ThomsonScattering/WithRayTracing/sim_initBlock3DRec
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
!!  Initializes the data (density, temperatures, etc) for a specified block needed to run
!!  the the Thomson scattering unit test. Specific routine for 3D rectangular geometries.
!!
!! ARGUMENTS
!!
!!  blockID : The block ID number to be initialized
!!
!!***

subroutine sim_initBlock3DRec (blockID)

  use Simulation_data,         ONLY : sim_sphereTSMradius,     &
                                      sim_densityTSM,          &
                                      sim_densitySUR,          &
                                      sim_printBlockVariables, &
                                      sim_sphereTSMcenterX,    &
                                      sim_sphereTSMcenterY,    &
                                      sim_sphereTSMcenterZ,    &
                                      sim_sphereTSMradius,     &
                                      sim_tempTSMelectrons,    &
                                      sim_tempTSMions,         &
                                      sim_tempSURelectrons,    &
                                      sim_tempSURions,         &
                                      sim_velXTSM,             &
                                      sim_velYTSM,             &
                                      sim_velZTSM,             &
                                      sim_velXSUR,             &
                                      sim_velYSUR,             &
                                      sim_velZSUR

  use Driver_interface,        ONLY : Driver_abortFlash

  use Grid_interface,          ONLY : Grid_getBlkIndexLimits, &
                                      Grid_getCellCoords,     &
                                      Grid_putPlaneData

  implicit none

#include "constants.h"
#include "Flash.h"

  integer, intent (in) :: blockID

  logical, save :: includeGuardCells = .false.

  logical  :: insideTSM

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

  real, allocatable :: cellEdgesX    (:)
  real, allocatable :: cellEdgesY    (:)
  real, allocatable :: cellEdgesZ    (:)
  real, allocatable :: dataBlockDens (:,:)
  real, allocatable :: dataBlockTele (:,:)
  real, allocatable :: dataBlockTion (:,:)
  real, allocatable :: dataBlockVelX (:,:)
  real, allocatable :: dataBlockVelY (:,:)
  real, allocatable :: dataBlockVelZ (:,:)
  real, allocatable :: dataBlockMassFractionTSM  (:,:)
  real, allocatable :: dataBlockMassFractionSUR  (:,:)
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
  allocate (dataBlockTele            (1:nCellsX,1:nCellsZ))
  allocate (dataBlockTion            (1:nCellsX,1:nCellsZ))
  allocate (dataBlockVelX            (1:nCellsX,1:nCellsZ))
  allocate (dataBlockVelY            (1:nCellsX,1:nCellsZ))
  allocate (dataBlockVelZ            (1:nCellsX,1:nCellsZ))
  allocate (dataBlockMassFractionTSM (1:nCellsX,1:nCellsZ))
  allocate (dataBlockMassFractionSUR (1:nCellsX,1:nCellsZ))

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
     ry = 0.5 * (y1 + y2) - sim_sphereTSMcenterY        ! local radial y-component from TSM sphere center

     do i = 1,nCellsX

        x1 = cellEdgesX (i)
        x2 = cellEdgesX (i+1)
        rx = 0.5 * (x1 + x2) - sim_sphereTSMcenterX     ! local radial x-component from TSM sphere center

        do k = 1,nCellsZ

           z1 = cellEdgesZ (k)
           z2 = cellEdgesZ (k+1)
           rz = 0.5 * (z1 + z2) - sim_sphereTSMcenterZ   ! local radial z-component from TSM sphere center

           insideTSM = (rx * rx + ry * ry + rz * rz <= sim_sphereTSMradius * sim_sphereTSMradius)

           if (insideTSM) then
               dataBlockDens            (i,k) = sim_densityTSM
               dataBlockTele            (i,k) = sim_tempTSMelectrons
               dataBlockTion            (i,k) = sim_tempTSMions
               dataBlockVelX            (i,k) = sim_velXTSM
               dataBlockVelY            (i,k) = sim_velYTSM
               dataBlockVelZ            (i,k) = sim_velZTSM
               dataBlockMassFractionTSM (i,k) = 1.0
               dataBlockMassFractionSUR (i,k) = 0.0
           else
               dataBlockDens            (i,k) = sim_densitySUR
               dataBlockTele            (i,k) = sim_tempSURelectrons
               dataBlockTion            (i,k) = sim_tempSURions
               dataBlockVelX            (i,k) = sim_velXSUR
               dataBlockVelY            (i,k) = sim_velYSUR
               dataBlockVelZ            (i,k) = sim_velZSUR
               dataBlockMassFractionTSM (i,k) = 0.0
               dataBlockMassFractionSUR (i,k) = 1.0
           end if

        end do
     end do
!
!
!    ...Store the current xz-planes of data.
!
!
     call Grid_putPlaneData (blockID,       &
                             CENTER,        &
                             DENS_VAR,      &
                             INTERIOR,      &
                             XZPLANE,       &
                             startPosition, &
                             dataBlockDens, &
                             dataSize       )

     call Grid_putPlaneData (blockID,       &
                             CENTER,        &
                             TELE_VAR,      &
                             INTERIOR,      &
                             XZPLANE,       &
                             startPosition, &
                             dataBlockTele, &
                             dataSize       )

     call Grid_putPlaneData (blockID,       &
                             CENTER,        &
                             TION_VAR,      &
                             INTERIOR,      &
                             XZPLANE,       &
                             startPosition, &
                             dataBlockTion, &
                             dataSize       )

     call Grid_putPlaneData (blockID,       &
                             CENTER,        &
                             VELX_VAR,      &
                             INTERIOR,      &
                             XZPLANE,       &
                             startPosition, &
                             dataBlockVelX, &
                             dataSize       )

     call Grid_putPlaneData (blockID,       &
                             CENTER,        &
                             VELY_VAR,      &
                             INTERIOR,      &
                             XZPLANE,       &
                             startPosition, &
                             dataBlockVelY, &
                             dataSize       )

     call Grid_putPlaneData (blockID,       &
                             CENTER,        &
                             VELZ_VAR,      &
                             INTERIOR,      &
                             XZPLANE,       &
                             startPosition, &
                             dataBlockVelZ, &
                             dataSize       )

     call Grid_putPlaneData (blockID,                  &
                             CENTER,                   &
                             TSM_SPEC,                 &
                             INTERIOR,                 &
                             XZPLANE,                  &
                             startPosition,            &
                             dataBlockMassFractionTSM, &
                             dataSize                  )

     call Grid_putPlaneData (blockID,                  &
                             CENTER,                   &
                             SUR_SPEC,                 &
                             INTERIOR,                 &
                             XZPLANE,                  &
                             startPosition,            &
                             dataBlockMassFractionSUR, &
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
  deallocate (dataBlockDens)
  deallocate (dataBlockTele)
  deallocate (dataBlockTion)
  deallocate (dataBlockVelX)
  deallocate (dataBlockVelY)
  deallocate (dataBlockVelZ)
  deallocate (dataBlockMassFractionTSM)
  deallocate (dataBlockMassFractionSUR)
!
!
!    ...Ready!
!
!
  return
end subroutine sim_initBlock3DRec
