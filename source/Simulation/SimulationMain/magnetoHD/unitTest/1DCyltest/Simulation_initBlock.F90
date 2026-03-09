!!****if* source/Simulation/SimulationMain/ProtonImaging/Simulation_initBlock
!!
!! NAME
!!
!!  Simulation_initBlock
!!
!! SYNOPSIS
!!
!!  Simulation_initBlock (integer (in) :: blockID)
!!
!! DESCRIPTION
!!
!!  Initializes the data for a specified block needed to run the proton imaging unit.
!!
!! ARGUMENTS
!!
!!  blockID : The block ID number to be initialized
!!
!!***

subroutine Simulation_initBlock (blockID)
   use Simulation_data
   use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
                             Grid_getCellCoords,     &
                             Grid_getBlkPtr,         &
                             Grid_releaseBlkPtr
  use Driver_interface,  ONLY : Driver_abortFlash
  

  implicit none

#include "constants.h"
#include "Flash.h"

  integer, intent (in) :: blockID
!
!
!    ...Call the 3D routine.
!
!
  integer :: i, j, k, n, istat, sizeX, sizeY, sizeZ, species
  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  integer :: axis(MDIM)

  real :: enerZone, ekinZone, eintZone
  real :: dx, dy, taper, radius, r0, v0
  real, allocatable, dimension(:) :: xCoord,yCoord,zCoord
  real, pointer, dimension(:,:,:,:) :: solnData, facexData, faceyData
  real :: perturbZ, y_out

! 					This is for loading in the B field
!!
!!!
  integer :: f_temp, blockID_data, ind_temp
  real, dimension(1000000) :: x, y, z, bx, by, bz
  ! real, dimension(64,2) :: x_lim, y_lim
  real :: error 
  error  = 0.000001
!!!   
!!
!  
  call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)

  sizeX = blkLimitsGC(HIGH,IAXIS)-blkLimitsGC(LOW,IAXIS)+1
  sizeY = blkLimitsGC(HIGH,JAXIS)-blkLimitsGC(LOW,JAXIS)+1
  sizeZ = blkLimitsGC(HIGH,KAXIS)-blkLimitsGC(LOW,KAXIS)+1

  allocate(xCoord(sizeX),stat=istat)
  allocate(yCoord(sizeY),stat=istat)
  allocate(zCoord(sizeZ),stat=istat)

  xCoord = 0.0
  yCoord = 0.0
  zCoord = 0.0


  if (NDIM == 3) call Grid_getCellCoords(KAXIS,blockID,CENTER,.TRUE.,zCoord,sizeZ)
  if (NDIM >= 2) call Grid_getCellCoords(JAXIS,blockID,CENTER,.TRUE.,yCoord,sizeY)
  call Grid_getCellCoords(IAXIS,blockID,CENTER,.TRUE.,xCoord,sizeX)


  !------------------------------------------------------------------------------




  call Grid_getBlkPtr(blockID,solnData,CENTER)

  solnData(DENS_VAR,:,:,:) = 1.0
  solnData(TEMP_VAR,:,:,:) = 1.0


  call Grid_releaseBlkPtr(blockID,solnData,CENTER)
  deallocate(xCoord)
  deallocate(yCoord)
  deallocate(zCoord)


end subroutine Simulation_initBlock
