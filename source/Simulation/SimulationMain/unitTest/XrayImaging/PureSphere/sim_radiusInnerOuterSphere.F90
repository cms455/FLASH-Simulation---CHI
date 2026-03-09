!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere/sim_radiusInnerOuterSphere
!!
!! NAME
!!
!!  sim_radiusInnerOuterSphere
!!
!! SYNOPSIS
!!
!!  sim_radiusInnerOuterSphere ()
!!
!! DESCRIPTION
!!
!!  Computes the radius of the inner and outer sphere from the 3D representation of
!!  the sphere in the domain. The inner sphere is defined as the largest sphere contained
!!  completely within the 3D blocky representation of the sphere. The outer sphere is
!!  the smallest sphere containing completely the 3D blocky representation of the sphere.
!!  Only the leaf blocks must be used to determine the inner and outer radii of these
!!  spheres.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!  Only the master processor will contain the true inner and outer sphere radius.
!!
!!***

subroutine sim_radiusInnerOuterSphere ()

  use Simulation_data,   ONLY : sim_centerX,                 &
                                sim_centerY,                 &
                                sim_centerZ,                 &
                                sim_globalComm,              &
                                sim_globalMe,                &
                                sim_radiusInnersphere,       &
                                sim_radiusOutersphere,       &
                                sim_sphereRadius

  use Driver_interface,  ONLY : Driver_abortFlash

  use Grid_interface,    ONLY : Grid_getBlkIndexLimits, &
                                Grid_getCellCoords,     &
                                Grid_getListOfBlocks

  use sim_interface,     ONLY : sim_minmaxReduceOperation

#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Flash.h"


  logical, save :: includeGuardCells = .false.

  logical  :: inside

  integer  :: block, blockID, blockCount
  integer  :: error
  integer  :: i,j,k
  integer  :: imin,imax
  integer  :: jmin,jmax
  integer  :: kmin,kmax
  integer  :: nCellsX, nCellsY, nCellsZ
  integer  :: reduceOperation

  real     :: rInnerSqr, rOuterSqr
  real     :: rmaxSqr, rminSqr
  real     :: rx, ry, rz
  real     :: x1, x2, y1, y2, z1, z2
  real     :: xmax, ymax, zmax
  real     :: xmin, ymin, zmin

  integer  :: blockList (1:MAXBLOCKS)

  integer  :: blkLimits   (LOW:HIGH,3)
  integer  :: blkLimitsGC (LOW:HIGH,3)

  real     :: radiusSphere (1:2)

  real, allocatable :: cellEdgesX (:)
  real, allocatable :: cellEdgesY (:)
  real, allocatable :: cellEdgesZ (:)
!
!
!     ...Get the list of leaf blocks on current processor.
!
!
  call Grid_getListOfBlocks (LEAF,   blockList, blockCount)
!
!
!    ...Loop over all leaf block and determine the local inner and outer
!       radius.
!
!
  rInnerSqr = sim_sphereRadius * sim_sphereRadius
  rOuterSqr = 0.0

  do block = 1, blockCount

     blockID = blockList (block)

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

     allocate (cellEdgesX (nCellsX+1))
     allocate (cellEdgesY (nCellsY+1))
     allocate (cellEdgesZ (nCellsZ+1))

     call Grid_getCellCoords (IAXIS, blockID, FACES, includeGuardCells, cellEdgesX, nCellsX+1)
     call Grid_getCellCoords (JAXIS, blockID, FACES, includeGuardCells, cellEdgesY, nCellsY+1)
     call Grid_getCellCoords (KAXIS, blockID, FACES, includeGuardCells, cellEdgesZ, nCellsZ+1)
!
!
!    ...Loop over all cells in current leaf block.
!
!
     do k = 1,nCellsZ
        z1 = cellEdgesZ (k)
        z2 = cellEdgesZ (k+1)
        rz = 0.5 * (z1 + z2) - sim_centerZ
        do j = 1,nCellsY
           y1 = cellEdgesY (j)
           y2 = cellEdgesY (j+1)
           ry = 0.5 * (y1 + y2) - sim_centerY
           do i = 1,nCellsX
              x1 = cellEdgesX (i)
              x2 = cellEdgesX (i+1)
              rx = 0.5 * (x1 + x2) - sim_centerX

              inside = (rx * rx + ry * ry + rz * rz <= sim_sphereRadius * sim_sphereRadius)

              if (inside) then
                  xmax      = max (abs (x1 - sim_centerX), abs (x2 - sim_centerX))
                  ymax      = max (abs (y1 - sim_centerY), abs (y2 - sim_centerY))
                  zmax      = max (abs (z1 - sim_centerZ), abs (z2 - sim_centerZ))
                  rmaxSqr   = xmax * xmax + ymax * ymax + zmax * zmax
                  rOuterSqr = max (rOuterSqr, rmaxSqr)
              else
                  xmin      = min (abs (x1 - sim_centerX), abs (x2 - sim_centerX))
                  ymin      = min (abs (y1 - sim_centerY), abs (y2 - sim_centerY))
                  zmin      = min (abs (z1 - sim_centerZ), abs (z2 - sim_centerZ))
                  rminSqr   = xmin * xmin + ymin * ymin + zmin * zmin
                  rInnerSqr = min (rInnerSqr, rminSqr)
              end if

           end do
        end do
     end do
!
!
!    ...Deallocate the intermediate arrays.
!
!
     deallocate (cellEdgesX)
     deallocate (cellEdgesY)
     deallocate (cellEdgesZ)
!
!
!    ...Next leaf block.
!
!
  end do

  sim_radiusInnersphere = sqrt (rInnerSqr)
  sim_radiusOutersphere = sqrt (rOuterSqr)
!
!
!    ...Calculate the inner and outer sphere radius at the master processor.
!
!
  call MPI_Op_Create (sim_minmaxReduceOperation, &
                      .true.,                    &
                      reduceOperation,           &
                      error                      )

  radiusSphere (1) = sim_radiusInnersphere
  radiusSphere (2) = sim_radiusOutersphere

  if (sim_globalMe == MASTER_PE) then

      call MPI_Reduce (MPI_IN_PLACE,                 &       ! do not send from master
                       radiusSphere,                 &       ! reduction result receiving array
                       2,                            &       ! number of elements to reduce
                       FLASH_REAL,                   &       ! type of elements to reduce
                       reduceOperation,              &       ! reduce operation
                       MASTER_PE,                    &       ! rank of reducing processor
                       sim_globalComm,               &       ! communicator handle
                       error                         )       ! error handle

      sim_radiusInnersphere = radiusSphere (1)
      sim_radiusOutersphere = radiusSphere (2)

  else

      call MPI_Reduce (radiusSphere,                 &       ! this is being sent from rank i process
                       radiusSphere,                 &       ! irrelevant on non-reducing processor
                       2,                            &       ! number of elements to reduce
                       FLASH_REAL,                   &       ! type of elements to reduce
                       reduceOperation,              &       ! reduce operation
                       MASTER_PE,                    &       ! rank of reducing processor
                       sim_globalComm,               &       ! communicator handle
                       error                         )       ! error handle
  end if

  call MPI_Op_Free (reduceOperation, error)
!
!
!    ...Ready!
!
!
  return
end subroutine sim_radiusInnerOuterSphere
