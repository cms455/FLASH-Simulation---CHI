!!****if* source/Simulation/SimulationMain/unitTest/Laser_RingOn3DCylCan/WithAngularAcceleration/sim_initBlock3DCyl
!!
!! NAME
!!
!!  sim_initBlock3DCyl
!!
!! SYNOPSIS
!!
!!  sim_initBlock3DCyl (integer (in) :: blockID)
!!
!! DESCRIPTION
!!
!!  Initializes the data (density and temperatures) for a specified block needed to run
!!  the the laser ring on a 3D cylindrical can unit test.
!!
!! ARGUMENTS
!!
!!  blockID : The block ID number to be initialized
!!
!!***

subroutine sim_initBlock3DCyl (blockID)

  use EnergyDeposition_data,   ONLY : ed_Avogadro

  use Simulation_data,         ONLY : sim_nc,     &
                                      sim_nw,     &
                                      sim_rmax,   &
                                      sim_phimax, &
                                      sim_Tw

  use Driver_interface,        ONLY : Driver_abortFlash

  use Grid_interface,          ONLY : Grid_getBlkIndexLimits, &
                                      Grid_getCellCoords,     &
                                      Grid_putPlaneData

  implicit none

#include "constants.h"
#include "Flash.h"

  integer, intent (in) :: blockID

  logical, save :: includeGuardCells = .false.

  integer  :: i,j,k
  integer  :: imin,imax
  integer  :: jmin,jmax
  integer  :: kmin,kmax
  integer  :: nCellsR, nCellsP, nCellsZ

  real     :: cellDensity
  real     :: cellTele
  real     :: cellTemp
  real     :: ne, Te
  real     :: Pcell, Pmax

  integer, dimension (1:2) :: dataSize
  integer, dimension (1:3) :: startPosition

  integer, dimension (LOW:HIGH,3) :: blkLimits
  integer, dimension (LOW:HIGH,3) :: blkLimitsGC

  real, allocatable :: cellEdgesR    (:)
  real, allocatable :: cellEdgesP    (:)
  real, allocatable :: dataBlockDens (:,:)
  real, allocatable :: dataBlockTele (:,:)
  real, allocatable :: dataBlockTemp (:,:)
!
!
!    ...Loop over all cells in current block and initialize the cells with
!       the needed data.
!
!
  call Grid_getBlkIndexLimits (blockID,    &
                               blkLimits,  &
                               blkLimitsGC )

  imin = blkLimits (LOW ,IAXIS)  ! min radial
  imax = blkLimits (HIGH,IAXIS)  ! max radial
  jmin = blkLimits (LOW ,JAXIS)  ! min z direction
  jmax = blkLimits (HIGH,JAXIS)  ! max z direction
  kmin = blkLimits (LOW ,KAXIS)  ! min phi angle
  kmax = blkLimits (HIGH,KAXIS)  ! max phi angle

  nCellsR = imax - imin + 1
  nCellsZ = jmax - jmin + 1
  nCellsP = kmax - kmin + 1

  allocate (cellEdgesR    (nCellsR+1))
  allocate (cellEdgesP    (nCellsP+1))
  allocate (dataBlockDens (1:nCellsR,1:nCellsP))
  allocate (dataBlockTele (1:nCellsR,1:nCellsP))
  allocate (dataBlockTemp (1:nCellsR,1:nCellsP))

  call Grid_getCellCoords (IAXIS, blockID, FACES, includeGuardCells, cellEdgesR, nCellsR+1)
  call Grid_getCellCoords (KAXIS, blockID, FACES, includeGuardCells, cellEdgesP, nCellsP+1)
!
!
!    ...Fill in the cell mass density in each cell. The goal is to provide a density
!       for each cell, such that the computed electron number density will correspond to
!       a linear gradient depending on the angular position Pcell of the cell:
!
!                                      ne (R) = nc * (1 - Pcell / Pmax)
!
!       where Pmax is the maximum angle of the domain (2 pi) and nc is the critical electron
!       number density. This will create an electron number density map inside the 3D
!       cylindrical can, such that the rays will experience angular but no radial acceleration.
!       The angular acceleration will point counterclockwise from 0 pi towards 2 pi. Inside
!       the energy deposition code, the 'ne' are calculated as follows:
!
!                ne (cell) = cellDensity (cell) * nAvogadro * Zbar / Abar
!
!       The values of Zbar and Abar are set equal to 1. for all cells, hence we are left with:
!
!                ne (cell) = cellDensity (cell) * nAvogadro
!
!       The required equation for each cell density becomes then:
!
!                cellDensity (cell) = (1 / nAvogadro) * nc * (1 - Pcell / Pmax)
!
!       These are the densities that will be stored. The constant electron temperature is set
!       as (Tw is the given temperature):
!
!                         Te (cell) = Tw
!
!
  do i = 1,nCellsR
     do k = 1,nCellsP

        Pcell = 0.5 * (cellEdgesP (k) + cellEdgesP (k+1))
        Pmax  = sim_phimax

        ne = sim_nc * (1.0 - Pcell / Pmax)
        Te = sim_Tw

        cellDensity = ne / ed_Avogadro
        cellTele    = Te
        cellTemp    = cellTele

        dataBlockDens (i,k) = cellDensity
        dataBlockTele (i,k) = cellTele
        dataBlockTemp (i,k) = cellTemp

     end do
  end do
!
!
!    ...Put the individual (R,P) disk data planes.
!
!
  dataSize (1) = nCellsR
  dataSize (2) = nCellsP

  do j = 1,nCellsZ

     startPosition (1) = 1
     startPosition (2) = j
     startPosition (3) = 1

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
                             TEMP_VAR,      &
                             INTERIOR,      &
                             XZPLANE,       &
                             startPosition, &
                             dataBlockTemp, &
                             dataSize       )

  end do
!
!
!    ...Deallocate the intermediate arrays.
!
!
  deallocate (cellEdgesR   )
  deallocate (cellEdgesP   )
  deallocate (dataBlockDens)
  deallocate (dataBlockTele)
  deallocate (dataBlockTemp)
!
!
!    ...Ready!
!
!
  return
end subroutine sim_initBlock3DCyl
