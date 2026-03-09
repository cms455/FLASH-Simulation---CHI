!!****if* source/Simulation/SimulationMain/radflaHD/SupernovaRad1D/Driver_computeCellLocations
!!
!! NAME
!!
!!  Driver_computeCellLocations
!!
!! SYNOPSIS
!!
!!  call Driver_computeCellLocations(integer(IN)  :: nLocations,
!!                                   logical(OUT)  :: cellisLocal(:),
!!                                   integer(OUT)  :: cellLocation(:,:),
!!                                   integer(IN)  :: nBlocks,
!!                                   integer(IN)  :: blockList,
!!                                   logical(IN),OPTIONAL  :: doBroadcast)
!!
!! DESCRIPTION
!!
!!  Compute one or more locations of special interest.
!!  A 'location' identifies a computational cell (at a given time) in a 
!!  globally unique way. A location is represented by a quintuple of integers
!!  as ( i, j, k, blockID, proc ), where i,j,k are cell indices in a block,
!!  and blockID identifies a local block ID in the task proc.
!!
!!  For each l in 1,..,nLocations, different criteria can be applied to
!!  locate a cell. Currently implemented:
!!   * Location of the very last cell. This is most useful for 1D configurations.
!!     This is currently hardwired for l=1.
!!   * A point location given by coordinate triple (rad_phot,lumY(l1),lumZ(l1)).
!!     Rad_phot is the radius of the photosphere, as returned by a call
!!     to Simulation_locatePhotosphere.
!!     The cell located will be the one with the shortest distance from the
!!     point thus designated, in the sense of distance from cell center.
!!     (Distance for non-Cartesian curved coordinates is implemented naively.)
!!     This is currently hardwired for l = l1, see implementation
!!     below.
!!   * A point location given by coordinate triple (lumRad(l),lumY(l),lumZ(l)).
!!     The cell located will be the one with the shortest distance from the
!!     point thus designated, in the sense of distance from cell center.
!!     (Distance for non-Cartesian curved coordinates is implemented naively.)
!!     This is currently hardwired for l1 < l <= l2, see implementation
!!     below.
!!
!!  The locations will typically be used to dump some data from the cell there
!!  to a file, or perhaps perform further local diagnostic calculations.
!!
!! ARGUMENTS
!!
!!   nLocations : Number of locations
!!
!!   cellisLocal : For each cell location, indicates whether it is local to
!!                 the executing task.
!!                 For each cell location, the corresponding element of
!!                 cellIsLocal will be TRUE in at most one task.
!!
!!   cellLocation : Returns the requested cell locations.
!!                  If doBroadcast is TRUE, the same location info will be
!!                  returned on all tasks; otherwise, the location info
!!                  is only complete for local cell locations.
!!
!!   nBlocks :     Number of blocks in block list
!!
!!   blockList :   A list of local blocks. Returned locations will usually
!!                 point to cells within the global union of such lists.
!!
!!   doBroadcast : Whether to do an MPI broadcast at the end to ensure that
!!                 the same location is returned on all procs.
!!
!!
!!
!!***

subroutine Driver_computeCellLocations(nLocations, cellIsLocal, cellLocation, &
     nBlocks, blockList, doBroadcast)
  use Grid_interface, ONLY: Grid_getBlkIndexLimits, Grid_getCellCoords
  use Driver_data, ONLY  : dr_globalMe, dr_globalNumProcs, dr_globalComm
  use Driver_data, ONLY  : dr_meshMe, dr_meshNumProcs, dr_meshComm

# include "Flash.h"
#include "Flash_mpi_implicitNone.fh"
# include "constants.h"


  integer, intent(IN)  :: nLocations
  logical, intent(OUT) :: cellIsLocal(nLocations)
  integer, intent(OUT) :: cellLocation(5,nLocations)
  integer, intent(IN)  :: nBlocks
  integer, intent(IN)  :: blockList(nBlocks)
  logical, intent(IN),OPTIONAL  :: doBroadcast

  integer,parameter :: l1 = 2, l2 = 4, l3 = 6
  real, save,dimension(l1:l2) :: lumRad = (/-1.0, 6.0e14,6.0e15/), lumY = (/0.,0.0,0.0/), lumZ =(/0.,0.0,0.0/)
  real, save,dimension(l2+1:l3) :: optDens = (/2./3., 0.01/) !Desired optical densities - FORFUTURE, UNUSED
  logical :: itsMyMesh, itCouldBeMe, itsMe(nLocations), doBroad
  integer :: lb, pbest(nLocations)
  integer :: error
  integer :: i,j,k,l
  integer :: blkLimitsGC(LOW:HIGH,MDIM), blkLimits(LOW:HIGH,MDIM)
  integer :: myLocation(5,nLocations)
  integer :: nFixedLocations
  real    :: myGoodness(2,nLocations), thisGoodness
  real    :: globalGoodness(2,nLocations)
  real    :: xc,yc,zc
  real    :: rad_phot

#ifdef FIXEDBLOCKSIZE
  real,dimension(GRID_ILO:GRID_IHI) :: xCenter
  real,dimension(GRID_JLO:GRID_JHI) :: yCenter
  real,dimension(GRID_KLO:GRID_KHI) :: zCenter
#else
  real, allocatable,dimension(:)::xCenter
  real, allocatable,dimension(:)::yCenter
  real, allocatable,dimension(:)::zCenter
#endif

  call Simulation_locatePhotosphere(rad_phot)
  lumRad(l1) = rad_phot

  if (present(doBroadcast)) then
     doBroad = dobroadcast
  else
     doBroad = .FALSE.
  end if
  
  nFixedLocations = min(nLocations,l2)
  myLocation(1:5,:) = -1

  ! each proc computes its best
  myGoodness(1,:) = huge(1.0)
  myGoodness(2,:) = - real(dr_meshMe)


  itsMyMesh = (dr_meshMe == dr_globalMe) !in first mesh?
  if (itsMyMesh .AND. (nBlocks > 0)) then
     itCouldBeMe = .TRUE.
!     myGoodness(1,1) = - (real(MAXBLOCKS-1)*dr_meshMe + real(nBlocks))
     myGoodness(1,1) =  - real(dr_meshMe)
     do lb = 1,nBlocks
!        call Grid_getBlkBoundBox(blklst(lb),boundBox)
        call Grid_getBlkIndexLimits(blockList(lb),blkLimits,blkLimitsGC)

#ifndef FIXEDBLOCKSIZE
        allocate(xCenter(blkLimits(LOW,IAXIS):blkLimits(HIGH,IAXIS)))
        allocate(yCenter(blkLimits(LOW,JAXIS):blkLimits(HIGH,JAXIS)))
        allocate(zCenter(blkLimits(LOW,KAXIS):blkLimits(HIGH,KAXIS)))
#endif
        call Grid_getCellCoords(IAXIS,blockList(lb),CENTER,.FALSE.,xCenter,size(xCenter))
        if (NDIM > 1) then
           call Grid_getCellCoords(JAXIS,blockList(lb),CENTER,.FALSE.,yCenter,size(yCenter))

           if (NDIM > 2) then
              call Grid_getCellCoords(KAXIS,blockList(lb),CENTER,.FALSE.,zCenter,size(zCenter))
           endif
        endif
        do k = blkLimits(LOW,KAXIS), blkLimits(HIGH,KAXIS)
           do j = blkLimits(LOW,JAXIS), blkLimits(HIGH,JAXIS)
              do i = blkLimits(LOW,IAXIS), blkLimits(HIGH,IAXIS)
                 zc = zCenter(k)
                 yc = yCenter(j)
                 xc = xCenter(i)
                 do l = l1, l2
                    thisGoodness = dist2(xc,yc,zc,lumRad(l),lumY(l),lumZ(l))
                    if (thisGoodness < myGoodness(1,l)) then
                       myGoodness(1,l) = min(thisGoodness, myGoodness(1,l))
                       myLocation(1,l) = i
                       myLocation(2,l) = j
                       myLocation(3,l) = k
                       myLocation(4,l) = blockList(lb)
                       myLocation(5,l) = dr_meshMe
                    end if
                 end do
              end do
           end do
        end do
#ifndef FIXEDBLOCKSIZE
     deallocate(xCenter)
     deallocate(yCenter)
     deallocate(zCenter)
#endif
     end do
  else
     itCouldBeMe = .FALSE.
  end if





  ! Global reduction using MPI_MINLOC


  call MPI_AllReduce (myGoodness, globalGoodness, nLocations, & 
       FLASH_2REAL, MPI_MinLoc, dr_globalComm, error)

  pbest(:) = int(-globalGoodness(2,:))

  myLocation(5,:) = pbest(:)


  ! Was I picked?
!  itsMe = (itCouldBeMe .AND. (globalGoodness(2,1) == -real(dr_meshMe)))
  itsMe(:) = (itCouldBeMe .AND. (pbest(:) == dr_meshMe))
  cellIsLocal(:) = ItsMe(:)
  if (itsMe(1)) then
     call Grid_getBlkIndexLimits(blockList(nBlocks),blkLimits,blkLimitsGC)
     myLocation(1,1) = blkLimits(HIGH,IAXIS)
     myLocation(2,1) = blkLimits(HIGH,JAXIS)
     myLocation(3,1) = blkLimits(HIGH,KAXIS)
     myLocation(4,1) = blockList(nBlocks)
     myLocation(5,1) = dr_globalMe
  end if

  ! - if yes, copy my saved location to output location


  if (doBroad) then
  ! broadcast from proc of best to all
     do l = 1,nLocations
        call MPI_Bcast(myLocation(1,l), 5, FLASH_INTEGER, pbest(l), dr_globalComm, error)
     end do
  end if

  cellLocation = myLocation
#if(0)
  print*,'cellLoc1',cellLocation(:,1),' @',dr_meshMe
  print*,'cellLoc2',cellLocation(:,2),' @',dr_meshMe
#endif

contains
  PURE real function dist2(xh,yh,zh, xt,yt,zt)
    real, intent(IN) :: xh,yh,zh, xt,yt,zt

    real :: dx, dy, dz
    dx = xh - xt
    dist2 = dx*dx
#if NDIM > 1
    dy = yh - yt
    dist2 = dist2 + dy*dy
#endif
#if NDIM == 3
    dz = zh - zt
    dist2 = dist2 + dz*dz
#endif
  end function dist2
end subroutine Driver_computeCellLocations
