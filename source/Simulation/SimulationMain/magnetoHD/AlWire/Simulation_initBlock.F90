!!****if* source/Simulation/SimulationMain/magnetoHD/AlWire/Simulation_initBlock
!!
!!
!!  Simulation_initBlock(integer(in) :: blockID) 
!!                       
!!
!!
!!
!! DESCRIPTION
!!
!!  Initializes fluid data (density, pressure, velocity, etc.) for
!!  a specified block.
!!
!!  AlWire Problem
!!
!!  Parameters:  blockID      The number of the block to initialize
!!
!! 
!! ARGUMENTS
!!
!!  blockID -          the number of the block to update
!!
!! 
!!
!!***

subroutine Simulation_initBlock(blockID)

  use Simulation_data

  use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
                             Grid_getCellCoords,     &
                             Grid_getDeltas, &
                             Grid_getBlkPtr, &
                             Grid_releaseBlkPtr
  
  implicit none

#include "constants.h"
#include "Flash.h"

  !! Arguments ------------------------
  integer, intent(in) :: blockID
  !! ----------------------------------
    
  integer :: i, j, k, n, istat, sizeX, sizeY, sizeZ
  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  real :: rZone, zZone, dx, dy, dz
  real, allocatable,dimension(:) :: xCoord,xCoordL,xCoordR,&
                                    yCoord,yCoordL,yCoordR,&
                                    zCoord,zCoordL,zCoordR
  real :: densZone, teleZone, tionZone, velxZone, velyZone, magzZone
  real :: enerZone, ekinZone, eintZone
  real, dimension(MDIM) :: del
  real, pointer, dimension(:,:,:,:) :: solnData, facexData,faceyData,facezData
  real :: x1,x2,x3
  
!* *********************************** *
!*  Get block limits to create grid    *
!* *********************************** *
  call Grid_getBlkIndexLimits(blockId,blkLimits,blkLimitsGC)

  sizeX = blkLimitsGC(HIGH,IAXIS)-blkLimitsGC(LOW,IAXIS)+1
  sizeY = blkLimitsGC(HIGH,JAXIS)-blkLimitsGC(LOW,JAXIS)+1
  sizeZ = blkLimitsGC(HIGH,KAXIS)-blkLimitsGC(LOW,KAXIS)+1

  allocate(xCoord(sizeX), stat=istat)
  allocate(xCoordL(sizeX),stat=istat)
  allocate(xCoordR(sizeX),stat=istat)

  allocate(yCoord(sizeY), stat=istat)
  allocate(yCoordL(sizeY),stat=istat)
  allocate(yCoordR(sizeY),stat=istat)

  allocate(zCoord(sizeZ), stat=istat)
  allocate(zCoordL(sizeZ),stat=istat)
  allocate(zCoordR(sizeZ),stat=istat)

  xCoord  = 0.0
  xCoordL = 0.0
  xCoordR = 0.0

  yCoord  = 0.0
  yCoordL = 0.0
  yCoordR = 0.0

  zCoord  = 0.0
  zCoordL = 0.0
  zCoordR = 0.0

!* ******************************************* *
!*  get coordinates for cells (center/edges)   *
!* ******************************************* *

  call Grid_getCellCoords(JAXIS,blockId,CENTER,    sim_gCell,yCoord, sizeY)
  call Grid_getCellCoords(JAXIS,blockId,LEFT_EDGE, sim_gCell,yCoordL,sizeY)
  call Grid_getCellCoords(JAXIS,blockId,RIGHT_EDGE,sim_gCell,yCoordR,sizeY)

  call Grid_getCellCoords(IAXIS,blockId,CENTER,    sim_gCell,xCoord, sizeX)
  call Grid_getCellCoords(IAXIS,blockId,LEFT_EDGE, sim_gCell,xCoordL,sizeX)
  call Grid_getCellCoords(IAXIS,blockId,RIGHT_EDGE,sim_gCell,xCoordR,sizeX)

  call Grid_getDeltas(blockID,del)
  dx = del(1)
  dy = del(2)
  dz = del(3)

!* ******************************************* *
!*  get solution data struct                   *
!* ******************************************* *

  call Grid_getBlkPtr(blockID, solnData, CENTER)
  
!* ************************** *
!* Set analytic background    *
!* ************************** *

  k = 1
  do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
     do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)

        ! x Coord at cell center
        if (i <=blkLimitsGC(HIGH,IAXIS)) then
           x1 = xCoord(i)
        else
           x1 = xCoord(i-1) + dx
        endif

        ! y Coord at cell center
        if (j <=blkLimitsGC(HIGH,JAXIS)) then
           x2 = yCoord(j)
        else
           x2 = yCoord(j-1) + dy
        endif

        ! define radius with respect to center
        rZone = x1
        zZone = x2

#ifdef XCTR_VAR
        solnData(XCTR_VAR, i,j,k) = rZone  ! Fill zonal coord data for magres_fullstate
#endif
    
        if (rZone < sim_rWire) then

           densZone = sim_densWire
       
        else

           densZone = sim_densVac 
       
        endif

        magzZone = 0.0 ! Initializing no magnetic field

        teleZone = 293.  ! Initial temperature (K)
        velxZone = 0.0
        velyZone = 0.0

        solnData(DENS_VAR,i,j,k) = densZone
#ifndef FLASH_3T
        solnData(TEMP_VAR,i,j,k) = teleZone
#else
        solnData(TELE_VAR,i,j,k) = teleZone
        solnData(TION_VAR,i,j,k) = tionZone
#endif
        solnData(VELX_VAR,i,j,k) = velxZone
        solnData(VELY_VAR,i,j,k) = velyZone
        solnData(MAGZ_VAR,i,j,k) = magzZone

     enddo
  enddo
  
  ! Release pointer
  call Grid_releaseBlkPtr(blockID,solnData,CENTER)

  deallocate(xCoord)
  deallocate(xCoordL)
  deallocate(xCoordR)

  deallocate(yCoord)
  deallocate(yCoordL)
  deallocate(yCoordR)

  deallocate(zCoord)
  deallocate(zCoordL)
  deallocate(zCoordR)
#if NFACE_VARS > 0
  if (sim_killdivb) then
     call Grid_getBlkPtr(blockID,facexData,FACEX)
     call Grid_getBlkPtr(blockID,faceyData,FACEY)
  endif
#endif
facexData = 0.
faceyData = 0.
call Grid_releaseBlkPtr(blockID,facexData,FACEX)
call Grid_releaseBlkPtr(blockID,faceyData,FACEY)

end subroutine Simulation_initBlock

