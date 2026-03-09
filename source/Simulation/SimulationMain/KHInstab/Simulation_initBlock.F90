!!****if* source/Simulation/SimulationMain/RHD_Riemann2D/Simulation_initBlock
!!
!! NAME
!!
!!  Simulation_initBlock
!!
!!
!! SYNOPSIS
!!
!!  Simulation_initBlock(integer(IN) :: blockID) 
!!                       
!!
!!
!!
!! DESCRIPTION
!!
!!  Initializes fluid data (density, pressure, velocity, etc.) for
!!  a specified block.
!!
!!  Reference: "Assessment of a high-resolution central scheme for
!!              the solution of the relativistic hydrodynamics equations"
!!
!!              Lucas-Serrano, A.; Font, J. A.; Ibanez, J. M.; Marti, J. M.
!!              A&A, v. 428, p. 703 (2004)
!!
!! 
!! ARGUMENTS
!!
!!  blockID -           the number of the block to update
!!  
!!
!!***

subroutine Simulation_initBlock(blockID)

  use Simulation_data, ONLY: sim_smallX, sim_gamma, sim_smallP

  use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
                             Grid_getCellCoords, &
                             Grid_putPointData


  implicit none

#include "constants.h"
#include "Flash.h"

  ! compute the maximum length of a vector in each coordinate direction 
  ! (including guardcells)
  
  integer, intent(in) :: blockID
  

  integer :: i, j, k, n
  real :: xx, yy,  zz, xxL, xxR, yyL, yyR
  real,allocatable, dimension(:) ::xCenter,xLeft,xRight,yCoord,zCoord, yLeft, yRight
  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  integer :: sizeX,sizeY,sizeZ
  integer, dimension(MDIM) :: axis
  real :: rhoZone,  velxZone, velyZone, velzZone, presZone, & 
          enerZone, gameZone, ekinZone, eintZone, gamcZone, factor
  
  logical :: gcell = .true.
  integer :: istat 
#if defined(FLASH_UHD_VOF) || defined(LEFT_SPEC)
  real :: fracaZone, fracbZone
#endif

  
  ! dump some output to stdout listing the paramters
!!$  if (sim_meshMe == MASTER_PE) then
!!$     
!!$     
!!$1    format (1X, 1P, 4(A7, E13.7, :, 1X))
!!$2    format (1X, 1P, 2(A7, E13.7, 1X), A7, I13)
!!$     
!!$  endif
!!$  
  
  ! get the integer index information for the current block
  call Grid_getBlkIndexLimits(blockId,blkLimits,blkLimitsGC)
  
  sizeX = blkLimitsGC(HIGH,IAXIS)
  sizeY = blkLimitsGC(HIGH,JAXIS)
  sizeZ = blkLimitsGC(HIGH,KAXIS)
  allocate(xLeft(sizeX),stat=istat)
  allocate(xRight(sizeX),stat=istat)
  allocate(xCenter(sizeX),stat=istat)
  allocate(yCoord(sizeY),stat=istat)
  allocate(yLeft(sizeY),stat=istat)
  allocate(yRight(sizeY),stat=istat)
  allocate(zCoord(sizeZ),stat=istat)
  xCenter = 0.0
  xLeft = 0.0
  xRight = 0.0
  yCoord = 0.0
  zCoord = 0.0

  if (NDIM == 3) call Grid_getCellCoords&
                      (KAXIS, blockId, CENTER,gcell, zCoord, sizeZ)
  if (NDIM >= 2) call Grid_getCellCoords&
                      (JAXIS, blockId, CENTER,gcell, yCoord, sizeY)

  call Grid_getCellCoords(IAXIS, blockId, LEFT_EDGE, gcell, xLeft, sizeX)
  call Grid_getCellCoords(IAXIS, blockId, CENTER, gcell, xCenter, sizeX)
  call Grid_getCellCoords(IAXIS, blockId, RIGHT_EDGE, gcell, xRight, sizeX)

  call Grid_getCellCoords(JAXIS, blockId, LEFT_EDGE, gcell, yLeft, sizeY)
  call Grid_getCellCoords(JAXIS, blockId, RIGHT_EDGE, gcell, yRight, sizeY)
!------------------------------------------------------------------------------

! Loop over cells in the block.  For each, compute the physical position of 
! its left and right edge and its center as well as its physical width.  
! Then decide which side of the initial discontinuity it is on and initialize 
! the hydro variables appropriately.


  do k = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
     
     ! get the coordinates of the cell center in the z-direction
     zz = zCoord(k)
     
     do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
        
        ! get the coordinates of the cell center in the y-direction
        yy = yCoord(j)
        yyL = yLeft(j)
        yyR = yRight(j)
        
        do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)
           
           ! get the cell center, left, and right positions in x
           xx  = xCenter(i)
           xxL = xLeft(i)
           xxR = xRight(i)

           velyZone = 0.01*SIN(4.*PI*xx)

           if (abs(yy-0.5) > 0.25) then
              rhoZone = 1.
              velxZone = 0.5
              velzZone = 0.
#if defined(FLASH_UHD_VOF) || defined(LEFT_SPEC)
              fracaZone = 1.
              fracbZone = 0.
#endif
           else
              rhoZone = 2.
              velxZone = -0.5
              velzZone = 0.
#if defined(FLASH_UHD_VOF) || defined(LEFT_SPEC)
              fracaZone = 0.
              fracbZone = 1.
#endif
           end if
           ! fracaZone = 1.
           ! fracbZone = 0.
           presZone = 2.5


           axis(IAXIS) = i
           axis(JAXIS) = j
           axis(KAXIS) = k

#if NSPECIES > 0
           !put in value of default species
           call Grid_putPointData(blockID, CENTER, SPECIES_BEGIN, EXTERIOR, &
                axis, 1.0e0-(NSPECIES-1)*sim_smallX)

           !if there is only 1 species, this loop will not execute
           do n = SPECIES_BEGIN+1,SPECIES_END
              call Grid_putPointData(blockID, CENTER, n, EXTERIOR, &
                   axis, sim_smallX)
           enddo
#endif
           ekinZone = 0.5*(velxZone*velxZone +velyZone*velyZone + velzZone*velzZone)
           eintZone = presZone / (sim_gamma-1.)
           eintZone = eintZone / rhoZone
           gameZone = sim_gamma
           gamcZone = sim_gamma

           enerZone = eintZone + ekinZone
           enerZone = max(enerZone, sim_smallP)

           ! Store the variables in the current zone via the database put methods
           ! data is put stored one cell at a time with this call to Grid_putData
           call Grid_putPointData(blockId, CENTER, DENS_VAR, EXTERIOR, axis, rhoZone)
           call Grid_putPointData(blockId, CENTER, PRES_VAR, EXTERIOR, axis, presZone)
           call Grid_putPointData(blockId, CENTER, VELX_VAR, EXTERIOR, axis, velxZone)
           call Grid_putPointData(blockId, CENTER, VELY_VAR, EXTERIOR, axis, velyZone)
           call Grid_putPointData(blockId, CENTER, VELZ_VAR, EXTERIOR, axis, velzZone)
#ifdef ENER_VAR
           call Grid_putPointData(blockId, CENTER, ENER_VAR, EXTERIOR, axis, enerZone)
#endif
#ifdef EINT_VAR
           call Grid_putPointData(blockId, CENTER, EINT_VAR, EXTERIOR, axis, eintZone)
#endif
#ifdef GAME_VAR          
           call Grid_putPointData(blockId, CENTER, GAME_VAR, EXTERIOR, axis, sim_gamma)
#endif
#ifdef GAMC_VAR
           call Grid_putPointData(blockId, CENTER, GAMC_VAR, EXTERIOR, axis, sim_gamma)
#endif
#ifdef FLASH_UHD_VOF
           call Grid_putPointData(blockId, CENTER, MFA_FRAC, EXTERIOR, axis, fracaZone)   
           call Grid_putPointData(blockId, CENTER, MFA_DENS, EXTERIOR, axis, rhoZone)   
           call Grid_putPointData(blockId, CENTER, MFA_EINT, EXTERIOR, axis, eintZone)   
           call Grid_putPointData(blockId, CENTER, MFA_GAMC, EXTERIOR, axis, sim_gamma)   
           call Grid_putPointData(blockId, CENTER, MFA_GAME, EXTERIOR, axis, sim_gamma)   

           call Grid_putPointData(blockId, CENTER, MFB_FRAC, EXTERIOR, axis, fracbZone)   
           call Grid_putPointData(blockId, CENTER, MFB_DENS, EXTERIOR, axis, rhoZone)   
           call Grid_putPointData(blockId, CENTER, MFB_EINT, EXTERIOR, axis, eintZone)   
           call Grid_putPointData(blockId, CENTER, MFB_GAMC, EXTERIOR, axis, sim_gamma)   
           call Grid_putPointData(blockId, CENTER, MFB_GAME, EXTERIOR, axis, sim_gamma)   

#endif
#ifdef LEFT_SPEC
           call Grid_putPointData(blockID, CENTER, LEFT_SPEC, EXTERIOR, &
                   axis, fracaZone )
           call Grid_putPointData(blockID, CENTER, RGHT_SPEC, EXTERIOR, &
                   axis, fracbZone )
#endif
        enddo
     enddo
  enddo

  !! Cleanup!  Must deallocate arrays
  deallocate(xLeft)
  deallocate(xRight)
  deallocate(xCenter)
  deallocate(yCoord)
  deallocate(zCoord)

 
  return
end subroutine Simulation_initBlock










