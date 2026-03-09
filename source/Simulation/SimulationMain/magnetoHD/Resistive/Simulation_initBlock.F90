!!****if* source/Simulation/SimulationMain/magnetoHD/Resistive/Simulation_initBlock
!!
!! NAME
!!
!!  Simulation_initBlock
!!
!!
!! SYNOPSIS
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
!!  Parameters:  blockID      The number of the block to initialize
!!
!! 
!! ARGUMENTS
!!
!!  blockID -          the number of the block to update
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
  real :: radius, dx, dy, dz
  real :: etax = 0.5
  real :: etay = 0.5
  real :: etaz = 0.5

  real, allocatable,dimension(:) :: xCoord,xCoordL,xCoordR,&
                                    yCoord,yCoordL,yCoordR,&
                                    zCoord,zCoordL,zCoordR
  real :: enerZone, ekinZone, eintZone
  real, dimension(MDIM) :: del
  real, pointer, dimension(:,:,:,:) :: solnData, facexData,faceyData,facezData

  call Grid_getBlkIndexLimits(blockId,blkLimits,blkLimitsGC)

!* *********************************** *
!*  Get block limits to create grid    *
!* *********************************** *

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
!*  get goordinates for cells (center/edges)   *
!* ******************************************* *

  call Grid_getCellCoords(IAXIS,blockId,CENTER,    sim_gCell,xCoord, sizeX)
  call Grid_getCellCoords(IAXIS,blockId,LEFT_EDGE, sim_gCell,xCoordL,sizeX)
  call Grid_getCellCoords(IAXIS,blockId,RIGHT_EDGE,sim_gCell,xCoordR,sizeX)

  if (NDIM >= 2) then
     call Grid_getCellCoords(JAXIS,blockId,CENTER,    sim_gCell,yCoord, sizeY)
     call Grid_getCellCoords(JAXIS,blockId,LEFT_EDGE, sim_gCell,yCoordL,sizeY)
     call Grid_getCellCoords(JAXIS,blockId,RIGHT_EDGE,sim_gCell,yCoordR,sizeY)
  endif
  
  if (NDIM == 3) then
     call Grid_getCellCoords(KAXIS,blockId,CENTER,    sim_gCell,zCoord, sizeZ)
     call Grid_getCellCoords(KAXIS,blockId,LEFT_EDGE, sim_gCell,zCoordL,sizeZ)
     call Grid_getCellCoords(KAXIS,blockId,RIGHT_EDGE,sim_gCell,zCoordR,sizeZ)
  endif

  call Grid_getDeltas(blockID,del)
  dx = del(1)
  dy = del(2)
  dz = del(3)

  call Grid_getBlkPtr(blockID,solnData,CENTER)

#if NFACE_VARS > 0
  if (sim_killdivb) then
     call Grid_getBlkPtr(blockID,facexData,FACEX)
     call Grid_getBlkPtr(blockID,faceyData,FACEY)
     call Grid_getBlkPtr(blockID,facezData,FACEZ)
  endif
#endif

  do k = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)+1
     do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)+1
        do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)+1

#if NFACE_VARS > 0
            facexData(MAG_FACE_VAR,i,j,k)=exp(-0.25*(yCoord(j)**2)/etaz)*exp(-0.25*(zCoord(k)**2)/etay)
            faceyData(MAG_FACE_VAR,i,j,k)=exp(-0.25*(xCoord(i)**2)/etaz)*exp(-0.25*(zCoord(k)**2)/etax)
            facezData(MAG_FACE_VAR,i,j,k)=exp(-0.25*(xCoord(i)**2)/etay)*exp(-0.25*(yCoord(j)**2)/etax)

            facexData(MAGI_FACE_VAR,i,j,k)=exp(-0.25*(yCoord(j)**2)/etaz)*exp(-0.25*(zCoord(k)**2)/etay)
            faceyData(MAGI_FACE_VAR,i,j,k)=exp(-0.25*(xCoord(i)**2)/etaz)*exp(-0.25*(zCoord(k)**2)/etax)
            facezData(MAGI_FACE_VAR,i,j,k)=exp(-0.25*(xCoord(i)**2)/etay)*exp(-0.25*(yCoord(j)**2)/etax)
#endif
        enddo
     enddo
  enddo



!* ************************************ *
! INIT, set primitives  
!
!* ************************************ *

  do k = blkLimitsGC(LOW,KAXIS),blkLimitsGC(HIGH,KAXIS)
     do j = blkLimitsGC(LOW,JAXIS),blkLimitsGC(HIGH,JAXIS)
        do i = blkLimitsGC(LOW,IAXIS),blkLimitsGC(HIGH,IAXIS)

           solnData(DENS_VAR,i,j,k)=  1.e9
           solnData(VELX_VAR,i,j,k)= 0.0
           solnData(VELY_VAR,i,j,k)= 0.0
           solnData(VELZ_VAR,i,j,k)= 0.0
 
           solnData(PRES_VAR,i,j,k)=  1.0

           solnData(TEMP_VAR,i,j,k)=  solnData(PRES_VAR,i,j,k)/solnData(DENS_VAR,i,j,k)


           ! Compute the gas energy and set the gamma-values needed for the EOS
           ekinZone = 0.5 * dot_product(solnData(VELX_VAR:VELZ_VAR,i,j,k),&
                                        solnData(VELX_VAR:VELZ_VAR,i,j,k))

           ! specific internal energy
           eintZone = solnData(PRES_VAR,i,j,k)/(sim_gamma-1.)/solnData(DENS_VAR,i,j,k)

           ! total specific gas energy
           enerZone = eintZone + ekinZone

           ! Take a limit value
           enerZone = max(enerZone, sim_smallP)
           solnData(ENER_VAR,i,j,k)=enerZone
           solnData(EINT_VAR,i,j,k)=eintZone
           solnData(GAMC_VAR,i,j,k)=sim_gamma
           solnData(GAME_VAR,i,j,k)=sim_gamma

            solnData(MAGX_VAR,i,j,k)=  exp(-0.25*(yCoord(j)**2)/etaz)*exp(-0.25*(zCoord(k)**2)/etay)
            solnData(MAGY_VAR,i,j,k)=  exp(-0.25*(xCoord(i)**2)/etaz)*exp(-0.25*(zCoord(k)**2)/etax)
            solnData(MAGZ_VAR,i,j,k)=  exp(-0.25*(xCoord(i)**2)/etay)*exp(-0.25*(yCoord(j)**2)/etax)
            solnData(DIVB_VAR,i,j,k)=  0.0

        enddo
     enddo
  enddo



  do k=blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
     do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
        do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)

#if NFACE_VARS > 0
           solnData(MAGX_VAR,i,j,k) = 0.5*(facexData(MAG_FACE_VAR,i,j,k)+facexData(MAG_FACE_VAR,i+1,j,k))
           solnData(MAGY_VAR,i,j,k) = 0.5*(faceyData(MAG_FACE_VAR,i,j,k)+faceyData(MAG_FACE_VAR,i,j+1,k))
           solnData(MAGZ_VAR,i,j,k) = 0.5*(facezData(MAG_FACE_VAR,i,j,k)+facezData(MAG_FACE_VAR,i,j,k+1))
#endif !NFACE_VARS

           ! Update the magnetic pressure
           solnData(MAGP_VAR,i,j,k) = .5*dot_product(solnData(MAGX_VAR:MAGZ_VAR,i,j,k),&
                                                     solnData(MAGX_VAR:MAGZ_VAR,i,j,k))
        enddo
     enddo
  enddo



  ! Release pointer
  call Grid_releaseBlkPtr(blockID,solnData,CENTER)

#if NFACE_VARS > 0
  if (sim_killdivb) then
     call Grid_releaseBlkPtr(blockID,facexData,FACEX)
     call Grid_releaseBlkPtr(blockID,faceyData,FACEY)
     call Grid_releaseBlkPtr(blockID,faceyData,FACEZ)
  endif
#endif

  deallocate(xCoord)
  deallocate(xCoordL)
  deallocate(xCoordR)

  deallocate(yCoord)
  deallocate(yCoordL)
  deallocate(yCoordR)

  deallocate(zCoord)
  deallocate(zCoordL)
  deallocate(zCoordR)
  
end subroutine Simulation_initBlock



