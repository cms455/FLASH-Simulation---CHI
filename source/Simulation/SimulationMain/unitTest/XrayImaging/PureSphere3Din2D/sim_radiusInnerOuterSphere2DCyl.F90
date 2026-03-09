!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere3Din2D/sim_radiusInnerOuterSphere2DCyl
!!
!! NAME
!!
!!  sim_radiusInnerOuterSphere2DCyl
!!
!! SYNOPSIS
!!
!!  sim_radiusInnerOuterSphere2DCyl ()
!!
!! DESCRIPTION
!!
!!  Computes the radius of the inner and outer sphere from the 2D cylindrical representation
!!  of the sphere in the domain. The inner sphere is defined as the largest sphere contained
!!  completely within the 2D blocky representation of the sphere. The outer sphere is
!!  the smallest sphere containing completely the 2D blocky representation of the sphere.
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

subroutine sim_radiusInnerOuterSphere2DCyl ()

  use Simulation_data,   ONLY : sim_centerR,                 &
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
  integer  :: i,j
  integer  :: imin,imax
  integer  :: jmin,jmax
  integer  :: nCellsR, nCellsZ
  integer  :: reduceOperation

  real     :: rInnerSqr, rOuterSqr
  real     :: rmaxSqr, rminSqr
  real     :: rr, rz
  real     :: r1, r2, z1, z2
  real     :: rmax, zmax
  real     :: rmin, zmin

  integer  :: blockList (1:MAXBLOCKS)

  integer  :: blkLimits   (LOW:HIGH,MDIM)
  integer  :: blkLimitsGC (LOW:HIGH,MDIM)

  real     :: radiusSphere (1:2)

  real, allocatable :: cellEdgesR (:)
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

     nCellsR = imax - imin + 1
     nCellsZ = jmax - jmin + 1

     allocate (cellEdgesR (nCellsR+1))
     allocate (cellEdgesZ (nCellsZ+1))

     call Grid_getCellCoords (IAXIS, blockID, FACES, includeGuardCells, cellEdgesR, nCellsR+1)
     call Grid_getCellCoords (JAXIS, blockID, FACES, includeGuardCells, cellEdgesZ, nCellsZ+1)
!
!
!    ...Loop over all cells in current leaf block.
!
!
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
               rmax      = max (abs (r1 - sim_centerR), abs (r2 - sim_centerR))
               zmax      = max (abs (z1 - sim_centerZ), abs (z2 - sim_centerZ))
               rmaxSqr   = rmax * rmax + zmax * zmax
               rOuterSqr = max (rOuterSqr, rmaxSqr)
           else
               rmin      = min (abs (r1 - sim_centerR), abs (r2 - sim_centerR))
               zmin      = min (abs (z1 - sim_centerZ), abs (z2 - sim_centerZ))
               rminSqr   = rmin * rmin + zmin * zmin
               rInnerSqr = min (rInnerSqr, rminSqr)
           end if

        end do
     end do
!
!
!    ...Deallocate the intermediate arrays.
!
!
     deallocate (cellEdgesR)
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
end subroutine sim_radiusInnerOuterSphere2DCyl
