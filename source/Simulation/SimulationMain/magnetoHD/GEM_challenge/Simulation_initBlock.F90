subroutine Simulation_initBlock(blockId)

  use Simulation_data
!  use Multispecies_interface,  ONLY : Multispecies_getProperty
  use Eos_data, ONLY : eos_singleSpeciesA, eos_singleSpeciesZ 
  use Grid_interface, ONLY : Grid_getBlkIndexLimits, Grid_getBlkPtr, Grid_releaseBlkPtr,&
    Grid_getCellCoords, Grid_putPointData, Grid_getDomainBoundBox, Grid_getDeltas
  use Eos_interface,   ONLY : Eos, Eos_wrapped
  
  implicit none

#include "constants.h"
#include "Flash.h"
#include "Eos.h"
!#include "UHD.h"

  integer,intent(IN) ::  blockId

  ! declare all local variables.
  integer :: i, j, k, n
  integer :: blkLimits(2, MDIM)
  integer :: blkLimitsGC(2, MDIM)
  integer :: axis(MDIM)
  real, allocatable :: xcent(:), ycent(:), zcent(:)
  real, allocatable :: xface(:), yface(:), zface(:)
  real :: mu_0, kb, mp, loc_pi
  real :: rho0, rho, tele, trad, tion, zbar, abar, beta, ne, p_th, p_mag
  real :: Bx, By, Bz, phaseB, loc_vx, loc_vy, loc_vz, loc_var
  integer :: species
  real, pointer, dimension(:,:,:,:) :: facexData,faceyData,facezData
  real, dimension(2, MDIM) :: domainDimensions
  logical,dimension(EOS_VARS+1:EOS_NUM)::eosMask=.false.
  real, dimension(EOS_NUM)  ::  eosData
  real, dimension(NSPECIES) :: eosMf
  integer :: eosMode = MODE_DENS_TEMP_GATHER !! TOFIX: can be retrieved in a cleaner manner ?
  integer :: vecLen = 1 !! TOFIX : why ?
  real, pointer :: blkPtr(:,:,:,:)
  real :: loc_reso, loc_posy
  real :: dx, dy, dz
  real :: Psi0
  real :: x1, x2, x3, dxBy, dyBx
  integer :: sizex, sizey, sizez
  real :: vecz, divB, curz
  real, dimension(MDIM) :: del

  real, allocatable,dimension(:) :: xCoord,xCoordL,xCoordR,&
                                    yCoord,yCoordL,yCoordR,&
                                    zCoord,zCoordL,zCoordR

#ifdef FIXEDBLOCKSIZE
  real, dimension(GRID_IHI_GC+1,GRID_JHI_GC+1,GRID_KHI_GC+1) :: Az,Ax,Ay
#else
  real, allocatable, dimension(:,:,:) :: Az,Ax,Ay
#endif

  loc_reso = 20.0/(5.0*24)
  loc_posy = 60.0*loc_reso - loc_reso/2.0

#ifdef FLASH_UHD_3T
  ! EOS stuff
  eosMask(EOS_EINTION) = .TRUE.
  eosMask(EOS_EINTELE) = .TRUE.
  eosMask(EOS_EINTRAD) = .TRUE.
  eosMask(EOS_PRESION) = .TRUE.
  eosMask(EOS_PRESELE) = .TRUE.
  eosMask(EOS_PRESRAD) = .TRUE.
#ifdef EOS_ENTRELE
  eosMask(EOS_ENTRELE) = .TRUE.
#endif
#ifdef EOS_ENTRRAD
  eosMask(EOS_ENTRRAD) = .TRUE.
#endif
#endif

  ! get the coordinate information for the current block from the database
  call Grid_getBlkIndexLimits(blockId,blkLimits,blkLimitsGC)

  allocate(xcent(blkLimitsGC(HIGH, IAXIS)))
  call Grid_getCellCoords(IAXIS, blockId, CENTER, .true., &
       xcent, blkLimitsGC(HIGH, IAXIS))
  allocate(ycent(blkLimitsGC(HIGH, JAXIS)))
  call Grid_getCellCoords(JAXIS, blockId, CENTER, .true., &
       ycent, blkLimitsGC(HIGH, JAXIS))
  allocate(zcent(blkLimitsGC(HIGH, KAXIS)))
  call Grid_getCellCoords(KAXIS, blockId, CENTER, .true., &
       zcent, blkLimitsGC(HIGH, KAXIS))

  ! Face positions
  allocate(xface(blkLimitsGC(HIGH, IAXIS)))
  call Grid_getCellCoords(IAXIS, blockId, LEFT_EDGE, .true., &
       xface, blkLimitsGC(HIGH, IAXIS))
  allocate(yface(blkLimitsGC(HIGH, JAXIS)))
  call Grid_getCellCoords(JAXIS, blockId, LEFT_EDGE, .true., &
       yface, blkLimitsGC(HIGH, JAXIS))
  allocate(zface(blkLimitsGC(HIGH, KAXIS)))
  call Grid_getCellCoords(KAXIS, blockId, LEFT_EDGE, .true., &
       zcent, blkLimitsGC(HIGH, KAXIS))

   call Grid_getBlkPtr(blockId, blkPtr)

  ! Get the dimensions of the global domain
  call Grid_getDomainBoundBox(domainDimensions)

#if NFACE_VARS > 0
  call Grid_getBlkPtr(blockID,facexData,FACEX)
  call Grid_getBlkPtr(blockID,faceyData,FACEY)
  call Grid_getBlkPtr(blockID,facezData,FACEZ)
  facexData(:,:,:,:)=0.0
  faceyData(:,:,:,:)=0.0
  facezData(:,:,:,:)=0.0
#endif

           ! print*, "IAXIS,JAXIS,KAXIS", IAXIS,JAXIS,KAXIS
           ! print*, "Bounds X:", domainDimensions(1,IAXIS),domainDimensions(2,IAXIS)
           ! print*, "Bounds Y:", domainDimensions(1,JAXIS),domainDimensions(2,JAXIS)
           ! print*, "Bounds Z:", domainDimensions(1,KAXIS),domainDimensions(2,KAXIS)

  !------------------------------------------------------------------------------

  !------------------------------------------------------------------------------

  sizeX = blkLimitsGC(HIGH,IAXIS)-blkLimitsGC(LOW,IAXIS)+1
  sizeY = blkLimitsGC(HIGH,JAXIS)-blkLimitsGC(LOW,JAXIS)+1
  sizeZ = blkLimitsGC(HIGH,KAXIS)-blkLimitsGC(LOW,KAXIS)+1

  allocate(xCoord(sizeX))
  allocate(xCoordL(sizeX))
  allocate(xCoordR(sizeX))

  allocate(yCoord(sizeY))
  allocate(yCoordL(sizeY))
  allocate(yCoordR(sizeY))

  allocate(zCoord(sizeZ))
  allocate(zCoordL(sizeZ))
  allocate(zCoordR(sizeZ))

  xCoord  = 0.0
  xCoordL = 0.0
  xCoordR = 0.0

  yCoord  = 0.0
  yCoordL = 0.0
  yCoordR = 0.0

  zCoord  = 0.0
  zCoordL = 0.0
  zCoordR = 0.0

#ifndef FIXEDBLOCKSIZE
  if (NDIM == 2) then
     allocate(Ax(sizeX+1,sizeY+1,1))
     allocate(Ay(sizeX+1,sizeY+1,1))
     allocate(Az(sizeX+1,sizeY+1,1))
  elseif (NDIM == 3) then
     allocate(Ax(sizeX+1,sizeY+1,sizeZ+1))
     allocate(Ay(sizeX+1,sizeY+1,sizeZ+1))
     allocate(Az(sizeX+1,sizeY+1,sizeZ+1))
  endif
#endif

  if (NDIM >= 2) then
     call Grid_getCellCoords(JAXIS,blockId,CENTER,    .true.,yCoord, sizeY)
     call Grid_getCellCoords(JAXIS,blockId,LEFT_EDGE, .true.,yCoordL,sizeY)
     call Grid_getCellCoords(JAXIS,blockId,RIGHT_EDGE,.true.,yCoordR,sizeY)
  endif

  call Grid_getCellCoords(IAXIS,blockId,CENTER,    .true.,xCoord, sizeX)
  call Grid_getCellCoords(IAXIS,blockId,LEFT_EDGE, .true.,xCoordL,sizeX)
  call Grid_getCellCoords(IAXIS,blockId,RIGHT_EDGE,.true.,xCoordR,sizeX)
  Az = -1000000.
  Ax = 0.
  Ay = 0.
  facexData = 0.
  faceyData = 0.

  call Grid_getDeltas(blockID,del)
  dx = del(1)
  dy = del(2)
  dz = del(3)
  Psi0 = sim_B1x*sim_Ly/PI
  Psi0 = 0.1

  !need to get the vector potential at the cell corners in order to initialize a 
  !numericall divergence free magnetic field at face centers

  if (NDIM == 2) then
    k = 1
    do j = blkLimitsGC(LOW,JAXIS),blkLimitsGC(HIGH,JAXIS)+1
      do i = blkLimitsGC(LOW,IAXIS),blkLimitsGC(HIGH,IAXIS)+1
#if NFACE_VARS > 1
        ! x Coord at cell corner
        if (i <=blkLimitsGC(HIGH,IAXIS)) then
          x1 = xCoordL(i)
        else
          x1 = xCoordR(i-1)
        endif

        ! y Coord at cell corner
        if (j <=blkLimitsGC(HIGH,JAXIS)) then
          x2 = yCoordL(j)
        else
          x2 = yCoordR(j-1)
        endif
#else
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
#endif
        Ax(i,j,k) = 0.
        Ay(i,j,k) = 0.
        Az(i,j,k) = sim_lambda*sim_B0*LOG(COSH( x2/sim_lambda )) + &
                    Psi0*cos( 2.*PI*x1/sim_Lx )*cos( PI*x2/sim_Ly )
      enddo
    enddo
  endif



  ! Loop over cells and set the initial state
  do k = blkLimitsGC(LOW,KAXIS),blkLimitsGC(HIGH,KAXIS)
     do j = blkLimitsGC(LOW,JAXIS),blkLimitsGC(HIGH,JAXIS)
        do i = blkLimitsGC(LOW,IAXIS),blkLimitsGC(HIGH,IAXIS)

           axis(IAXIS) = i
           axis(JAXIS) = j
           axis(KAXIS) = k

           rho = sim_rho*(1.0 - TANH(ycent(j)/sim_lambda)**2.0) + sim_rhoInf

           call Grid_putPointData(blockId, CENTER, DENS_VAR, EXTERIOR, axis, rho)           
#ifdef FLASH_UHD_3T           
           call Grid_putPointData(blockId, CENTER, TION_VAR, EXTERIOR, axis, sim_Ti)
           call Grid_putPointData(blockId, CENTER, TELE_VAR, EXTERIOR, axis, sim_Te)
           call Grid_putPointData(blockId, CENTER, TRAD_VAR, EXTERIOR, axis, 0.0)
#else
           !call Grid_putPointData(blockId, CENTER, TEMP_VAR, EXTERIOR, axis, .5*(sim_Te+sim_Ti))
#endif           
           

           loc_vx = 0.0
           loc_vy = 0.0
           loc_vz = 0.0

           call Grid_putPointData(blockId, CENTER, VELX_VAR, EXTERIOR, axis, loc_vx)           
           call Grid_putPointData(blockId, CENTER, VELY_VAR, EXTERIOR, axis, loc_vy)
           call Grid_putPointData(blockId, CENTER, VELZ_VAR, EXTERIOR, axis, loc_vz)

#if NFACE_VARS == 0
           Bx =  sim_B0*TANH(ycent(j)/sim_lambda) - &
                sim_B1x*SIN(PI*ycent(j)/sim_Ly)*COS(2.0*PI*xcent(i)/sim_Lx)
           By = sim_B1y*SIN(2.0*PI*xcent(i)/sim_Lx)*COS(PI*ycent(j)/sim_Ly)
           Bz = 0.0

           ! Cell-centered field
           call Grid_putPointData(blockId, CENTER, MAGX_VAR, EXTERIOR, axis, Bx) 
           call Grid_putPointData(blockId, CENTER, MAGY_VAR, EXTERIOR, axis, By) 
           call Grid_putPointData(blockId, CENTER, MAGZ_VAR, EXTERIOR, axis, Bz) 
#endif
           
           ! Cell face-centered field eeded for StaggeredMesh scheme
#if NFACE_VARS > 0
             facexData(MAG_FACE_VAR,i,j,k)=  (Az(i,j+1,k) - Az(i,j,k))/dy !+ sim_B0*tanh(yCoordR(j))
             faceyData(MAG_FACE_VAR,i,j,k)= -(Az(i+1,j,k) - Az(i,j,k))/dx
#if NDIM == 3
#endif

#endif
#ifdef VECZ_VAR
          if (NFACE_VARS > 1) then
            vecz = .25*(Az(i,j,k)+Az(i+1,j,k)+Az(i,j+1,k)+Az(i+1,j+1,k))
          else
            vecz = Az(i,j,k)
          endif
          call Grid_putPointData(blockId, CENTER, VECZ_VAR, EXTERIOR, axis, vecz) 

#endif

        enddo
     enddo
  enddo

  !initialize face-centered mag. fields
  do k = blkLimitsGC(LOW,KAXIS),blkLimitsGC(HIGH,KAXIS)
     do j = blkLimitsGC(LOW,JAXIS),blkLimitsGC(HIGH,JAXIS)
        do i = blkLimitsGC(LOW,IAXIS),blkLimitsGC(HIGH,IAXIS)
           axis(IAXIS) = i
           axis(JAXIS) = j
           axis(KAXIS) = k
#if NFACE_VARS > 0

           Bx = .5*(facexData(MAG_FACE_VAR,i,j,k) + facexData(MAG_FACE_VAR,i+1,j,k))
           By = .5*(faceyData(MAG_FACE_VAR,i,j,k) + faceyData(MAG_FACE_VAR,i,j+1,k))
           Bz = 0.0

           p_mag = .5*(Bx*Bx + By*By + Bz*Bz)
           ! Cell-centered field
           call Grid_putPointData(blockId, CENTER, PRES_VAR, EXTERIOR, axis, .5*sim_B0**2) 
           call Grid_putPointData(blockId, CENTER, MAGX_VAR, EXTERIOR, axis, Bx) 
           call Grid_putPointData(blockId, CENTER, MAGY_VAR, EXTERIOR, axis, By) 
           call Grid_putPointData(blockId, CENTER, MAGZ_VAR, EXTERIOR, axis, Bz) 
           call Grid_putPointData(blockId, CENTER, MAGP_VAR, EXTERIOR, axis, p_mag) 
#if NDIM == 1
           divB = 0.
#elif NDIM >= 2
           divB = &
                  (facexData(MAG_FACE_VAR,i+1,j,  k  ) - facexData(MAG_FACE_VAR,i,j,k))/dx &
                + (faceyData(MAG_FACE_VAR,i,  j+1,k  ) - faceyData(MAG_FACE_VAR,i,j,k))/dy
#if NDIM == 3
           divB = divB + (facezData(MAG_FACE_VAR,i,  j,  k+1) - facezData(MAG_FACE_VAR,i,j,k))/dz
#endif
#endif
           call Grid_putPointData(blockId, CENTER, DIVB_VAR, EXTERIOR, axis, divB) 
#endif
#ifdef CURZ_VAR
#endif 

        enddo
     enddo
  enddo

#ifdef CURZ_VAR
  k=1
  do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
     do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)
       axis(IAXIS) = i
       axis(JAXIS) = j
       axis(KAXIS) = k
       dxBy = 0.5/dx*(blkPtr(MAGY_VAR,i+1,j,k) - blkPtr(MAGY_VAR,i-1,j,k))
       dyBx = 0.5/dy*(blkPtr(MAGX_VAR,i,j+1,k) - blkPtr(MAGX_VAR,i,j-1,k))
       curz = dxBy - dyBx
        ! Az(i,j,k) = sim_lambda*sim_B0*LOG(COSH( x2/sim_lambda )) + &
        !             Psi0*cos( 2.*PI*x1/sim_Lx )*cos( PI*x2/sim_Ly )
       ! curz = &
       !         (faceyData(MAG_FACE_VAR,i+1,j,k)-faceyData(MAG_FACE_VAR,i,j,k))/dx &
       !        -(facexData(MAG_FACE_VAR,i,j+1,k)-facexData(MAG_FACE_VAR,i,j,k))/dy
        call Grid_putPointData(blockId, CENTER, CURZ_VAR, EXTERIOR, axis, curz) 
        if (curz > 5.) then
          !print *, faceyData(MAG_FACE_VAR,i+1,j,k), i+1
          !print *, facexData(MAG_FACE_VAR,i,j+1,k), j+1
          !print *, ''
        endif

     enddo
  enddo
#endif

!!!! EOS
#ifdef FLASH_UHD_3T
  call Eos_wrapped(MODE_DENS_TEMP_GATHER,blkLimits,blockId)
#else
 call Eos_wrapped(MODE_DENS_PRES,blkLimits,blockId)
!  call Eos_wrapped(MODE_DENS_EI,blkLimits,blockId)
#endif  
  !call Eos_wrapped(eosmode,blkLimits,blockId)

#if NFACE_VARS > 0
     call Grid_releaseBlkPtr(blockID,facexData,FACEX)
     call Grid_releaseBlkPtr(blockID,faceyData,FACEY)
     call Grid_releaseBlkPtr(blockID,facezData,FACEZ)
#endif

  call Grid_releaseBlkPtr(blockID,blkPtr)
  deallocate(xcent)
  deallocate(ycent)
  deallocate(zcent)
  deallocate(xface)
  deallocate(yface)
  deallocate(zface)
  
  deallocate(xCoord)
  deallocate(xCoordL)
  deallocate(xCoordR)

  deallocate(yCoord)
  deallocate(yCoordL)
  deallocate(yCoordR)

  deallocate(zCoord)
  deallocate(zCoordL)
  deallocate(zCoordR)

#ifndef FIXEDBLOCKSIZE
  deallocate(Az)
  deallocate(Ax)
  deallocate(Ay)
#endif

   return
end subroutine Simulation_initBlock
