!!****if* source/Simulation/SimulationMain/magnetoHD/AnisoCond/Simulation_initBlock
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
!!  
!!  Initializes fluid data for a specified block.
!!  This version sets up a 2D version of shock-tube type anisotropic conduction test problem.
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
                             Grid_getCellCoords, &
                             Grid_getBlkPtr,     &
                             Grid_releaseBlkPtr
  use RadTrans_interface, ONLY: RadTrans_mgdEFromT

  implicit none

#include "constants.h"
#include "Flash.h"


  !!$ Arguments -------------------
  integer, intent(in) :: blockID
  !!$------------------------------

  integer :: i, j, k, n, istat, sizeX, sizeY, sizeZ
  integer :: axis(MDIM)
  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  real :: xx, yy, zz, rr, tradActual
  real, allocatable, dimension(:) :: xCoord,yCoord,zCoord
  real :: tempinit, bxinit, byinit, bzinit
  real :: enerZone, ekinZone, eintZone
  real, pointer, dimension(:,:,:,:) :: solnData, facexData,faceyData,facezData


  ! dump some output to stdout listing the paramters
!!$   if (sim_meshMe == MASTER_PE) then
!!$1    format (1X, 1P, 4(A7, E13.7, :, 1X))
!!$2    format (1X, 1P, 2(A7, E13.7, 1X), A7, I13)
!!$  endif

  call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)

  sizeX = blkLimitsGC(HIGH,IAXIS)-blkLimitsGC(LOW,IAXIS)+1
  sizeY = blkLimitsGC(HIGH,JAXIS)-blkLimitsGC(LOW,JAXIS)+1
  sizeZ = blkLimitsGC(HIGH,KAXIS)-blkLimitsGC(LOW,KAXIS)+1

  allocate(xCoord(sizeX), stat=istat)
  allocate(yCoord(sizeY), stat=istat)
  allocate(zCoord(sizeZ), stat=istat)

  xCoord  = 0.0
  yCoord  = 0.0
  zCoord  = 0.0

  if (NDIM == 3) call Grid_getCellCoords(KAXIS, blockID, CENTER,sim_gCell, zCoord, sizeZ)
  if (NDIM >= 2) call Grid_getCellCoords(JAXIS, blockID, CENTER,sim_gCell, yCoord, sizeY)
  call Grid_getCellCoords(IAXIS, blockID, CENTER,     sim_gCell, xCoord,  sizeX)
!------------------------------------------------------------------------------

  call Grid_getBlkPtr(blockID,solnData,CENTER)

#if NFACE_VARS > 0
  if (sim_killdivb) then
     call Grid_getBlkPtr(blockID,facexData,FACEX)
     call Grid_getBlkPtr(blockID,faceyData,FACEY)
     if (NDIM == 3) call Grid_getBlkPtr(blockID,facezData,FACEZ)
  endif
#endif

  ! Convert units
  tempinit = sim_tempinit*1.e3*11605.   ! keV --> K
  bxinit = sim_bxinit*1.e4/sqrt(4*PI)   ! T --> G
  byinit = sim_byinit*1.e4/sqrt(4*PI)   ! T --> G
  bzinit = sim_bzinit*1.e4/sqrt(4*PI)   ! T --> G

  ! Loop over cells in the block.
  do k = blkLimitsGC(LOW,KAXIS),blkLimitsGC(HIGH,KAXIS)
     zz = zCoord(k)
     
     do j = blkLimitsGC(LOW,JAXIS),blkLimitsGC(HIGH,JAXIS)
        yy = yCoord(j)

        do i = blkLimitsGC(LOW,IAXIS),blkLimitsGC(HIGH,IAXIS)
           xx  = xCoord(i)

           axis(IAXIS) = i
           axis(JAXIS) = j
           axis(KAXIS) = k

           rr = sqrt(xx**2. + yy**2.)
           if (NDIM == 3) rr = sqrt(xx**2. + yy**2. + zz**2.)

           solnData(DENS_VAR,i,j,k)  = sim_rhoinit
           solnData(VELX_VAR,i,j,k)  = 0.0
           solnData(VELX_VAR,i,j,k)  = 0.0
           solnData(VELY_VAR,i,j,k)  = 0.0
           solnData(VELZ_VAR,i,j,k)  = 0.0
           solnData(TEMP_VAR,i,j,k)  = tempinit*exp(-rr**2./0.1)

#ifdef FLASH_3T
           solnData(TELE_VAR,i,j,k)  = tempinit*exp(-rr**2./0.1)
           solnData(TION_VAR,i,j,k)  = solnData(TELE_VAR,i,j,k)
           call RadTrans_mgdEFromT(blockID, axis, tempinit, tradActual)
           solnData(TRAD_VAR,i,j,k)  = tradActual
#endif

           solnData(MAGX_VAR,i,j,k)  = bxinit
           solnData(MAGY_VAR,i,j,k)  = byinit
           solnData(MAGZ_VAR,i,j,k)  = bzinit

#if NFACE_VARS > 0
           if (sim_killdivb) then
              facexData(MAG_FACE_VAR,i,j,k) = bxinit
              faceyData(MAG_FACE_VAR,i,j,k) = byinit
              if (NDIM == 3) facezData(MAG_FACE_VAR,i,j,k) = bzinit
           endif
#endif

           solnData(DIVB_VAR,i,j,k)  = 0.
           solnData(MAGP_VAR,i,j,k)  = 0.5*(solnData(MAGX_VAR,i,j,k) **2 &
                                          + solnData(MAGY_VAR,i,j,k) **2 &
                                          + solnData(MAGZ_VAR,i,j,k) **2)

           solnData(GAMC_VAR,i,j,k)=sim_gamma
           solnData(GAME_VAR,i,j,k)=sim_gamma

!           solnData(PRES_VAR,i,j,k) = solnData(DENS_VAR,i,j,k)*solnData(TELE_VAR,i,j,k)*solnData(GAME_VAR,i,j,k)

           ! specific internal energy
!           eintZone = solnData(PRES_VAR,i,j,k)/(solnData(GAME_VAR,i,j,k)-1.)/solnData(DENS_VAR,i,j,k)

!           solnData(ENER_VAR,i,j,k)=eintZone
!           solnData(EINT_VAR,i,j,k)=eintZone
!           solnData(TEMP_VAR,i,j,k)=solnData(TELE_VAR,i,j,k)

        enddo
     enddo
  enddo


  ! Release pointer
  call Grid_releaseBlkPtr(blockID,solnData,CENTER)

#if NFACE_VARS > 0
  if (sim_killdivb) then
     call Grid_releaseBlkPtr(blockID,facexData,FACEX)
     call Grid_releaseBlkPtr(blockID,faceyData,FACEY)
     if (NDIM == 3) call Grid_releaseBlkPtr(blockID,facezData,FACEZ)
  endif
#endif


  deallocate(xCoord)
  deallocate(yCoord)
  deallocate(zCoord)
  
end subroutine Simulation_initBlock
