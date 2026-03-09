!!****if* source/Simulation/SimulationMain/magnetoHD/unitTest/AnisoCond/Simulation_initBlock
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
  use Conductivity_interface, ONLY : Conductivity

  use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
                             Grid_getCellCoords, &
                             Grid_getBlkPtr,     &
                             Grid_releaseBlkPtr

  implicit none

#include "constants.h"
#include "Flash.h"


  !!$ Arguments -------------------
  integer, intent(in) :: blockID
  !!$------------------------------

  integer :: i, j, k, n, istat, sizeX, sizeY, sizeZ, ii
  integer :: axis(MDIM)
  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  real :: xx, yy, zz, tempInit, tnow, bxInit, byInit, bzInit
  real :: xCtr, yCtr, zCtr
  real :: rotang, rotangx, rotangy, xrot, yrot, zrot, dx1, dx2, dy1, dy2
  real :: xi1, xi2, xi3, xi4, xi5, xi6, yi1, yi2, yi3, yi4, yi5, yi6, zi1, zi2, zi3, zi4, zi5, zi6
  real, allocatable, dimension(:) :: xCoord,yCoord,zCoord
  real :: cond_zone(3), diff_coeff(3), chi_par, chi_perp, chi_cross
  real, parameter :: unusedTemperature = -1e20
  real, save :: unusedMassFrac(NSPECIES)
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

  xCtr = (sim_xmax+sim_xmin)/2.
  yCtr = (sim_ymax+sim_ymin)/2.
  zCtr = (sim_zmax+sim_zmin)/2.

  ! Convert units
  tempInit = sim_tempinit* sim_keV2kelvin   ! keV --> K
  bxInit = sim_bxinit*1.e4/sqrt(4*PI)   ! T --> G
  byInit = sim_byinit*1.e4/sqrt(4*PI)   ! T --> G
  bzInit = sim_bzinit*1.e4/sqrt(4*PI)   ! T --> G

  rotang = atan2(byInit,bxInit)

  ! Initialize profile at t=toff
  tnow = sim_toff

  ! Loop over cells in the block.
  do k = blkLimitsGC(LOW,KAXIS),blkLimitsGC(HIGH,KAXIS)
     zz = zCoord(k)
     
     do j = blkLimitsGC(LOW,JAXIS),blkLimitsGC(HIGH,JAXIS)
        yy = yCoord(j)

        do i = blkLimitsGC(LOW,IAXIS),blkLimitsGC(HIGH,IAXIS)
           xx  = xCoord(i)

           xrot = xx*cos(rotang) + yy*sin(rotang)   !! the rotated x-coordinate is in direction parallel to B-field
           yrot = -xx*sin(rotang) + yy*cos(rotang)   !! the rotated y-coordinate is in direction perpendicular to B-field

           axis(IAXIS) = i
           axis(JAXIS) = j
           axis(KAXIS) = k

           solnData(DENS_VAR,i,j,k)  = sim_rhoinit
           solnData(TEMP_VAR,i,j,k)  = tempInit
#ifdef TELE_VAR
           solnData(TELE_VAR,i,j,k)  = solnData(TEMP_VAR,i,j,k)
#endif
#ifdef TION_VAR
           solnData(TION_VAR,i,j,k)  = solnData(TEMP_VAR,i,j,k)
#endif
#ifdef TRAD_VAR
           solnData(TRAD_VAR,i,j,k)  = solnData(TEMP_VAR,i,j,k)
#endif

           call Conductivity(solnData, cond_zone, diff_coeff, 2)
           chi_par = diff_coeff(1)
           chi_perp = diff_coeff(2)
           chi_cross = diff_coeff(3)

!           if (yy > (sim_ymax+sim_ymin)/2.) then        !! marks which cells to be refined for AMR run
!           if (yy > yCtr-0.3 .and. yy < yCtr+0.3) then        !! marks which cells to be refined for AMR run
!              solnData(MREF_VAR,i,j,k) = 1.
!           else
!              solnData(MREF_VAR,i,j,k) = 0.
!           end if

           !! The 2D run uses the rotated coordinates, will work with UG or AMR
#if NDIM == 2
           solnData(TEMP_VAR,i,j,k) = tempInit/((4.*PI*tnow)*sqrt(chi_par*chi_perp))*&
                      exp(-xrot**2./(4.*chi_par*tnow) - yrot**2./(4.*chi_perp*tnow))

           do ii = 1, 100
              !! positions for "image sources"
              if (mod(ii,2) /= 0) then
                 rotangx = PI - rotang      !! rotangx is new rotation angle after reflecting across x-boundary
                 rotangy = 2*PI - rotang    !! rotangy is new rotation angle after reflecting across y-boundary
              else
                 rotangx = rotang
                 rotangy = rotang
              end if
              dx1 = ii*2*(sim_xmin - (sim_xmin+sim_xmax)/2)
              dx2 = ii*2*(sim_xmax + (sim_xmin+sim_xmax)/2)
              dy1 = ii*2*(sim_ymin - (sim_ymin+sim_ymax)/2)
              dy2 = ii*2*(sim_ymax + (sim_ymin+sim_ymax)/2)
              xi1 = (xx - dx1)*cos(rotangx) + yy*sin(rotangx)
              yi1 = -(xx - dx1)*sin(rotangx) + yy*cos(rotangx)
              xi2 = (xx - dx2)*cos(rotangx) + yy*sin(rotangx)
              yi2 = -(xx - dx2)*sin(rotangx) + yy*cos(rotangx)
              xi3 = xx*cos(rotangy) + (yy - dy1)*sin(rotangy)
              yi3 = -xx*sin(rotangy) + (yy - dy1)*cos(rotangy)
              xi4 = xx*cos(rotangy) + (yy - dy2)*sin(rotangy)
              yi4 = -xx*sin(rotangy) + (yy - dy2)*cos(rotangy)

              !! Add "image sources" which will impose the Neumann no-flux boundary condition
              solnData(TEMP_VAR,i,j,k) = solnData(TEMP_VAR,i,j,k) + tempInit/((4.*PI*tnow)*sqrt(chi_par*chi_perp))*&
                           exp(-xi1**2./(4.*chi_par*tnow) - yi1**2./(4.*chi_perp*tnow)) + &
                         tempInit/((4.*PI*tnow)*sqrt(chi_par*chi_perp))*&
                           exp(-xi2**2./(4.*chi_par*tnow) - yi2**2./(4.*chi_perp*tnow)) + &
                         tempInit/((4.*PI*tnow)*sqrt(chi_par*chi_perp))*&
                           exp(-xi3**2./(4.*chi_par*tnow) - yi3**2./(4.*chi_perp*tnow)) + &
                         tempInit/((4.*PI*tnow)*sqrt(chi_par*chi_perp))*&
                           exp(-xi4**2./(4.*chi_par*tnow) - yi4**2./(4.*chi_perp*tnow))
           end do
#endif


           !! 3D run assumes field is only rotated in x-y plane (no z component)
#if NDIM == 3
           solnData(TEMP_VAR,i,j,k) = tempInit/((4.*PI*tnow)**(3./2.)*sqrt(chi_perp*chi_par*chi_perp))*&
                      exp(-xrot**2./(4.*chi_par*tnow) - yrot**2./(4.*chi_perp*tnow) - zz**2./(4.*chi_perp*tnow))

           do ii = 1, 100
              !! positions for "image sources"
              if (mod(ii,2) /= 0) then
                 rotangx = PI - rotang      !! rotangx is new rotation angle after reflecting across x-boundary
                 rotangy = 2*PI - rotang    !! rotangy is new rotation angle after reflecting across y-boundary
              else
                 rotangx = rotang
                 rotangy = rotang
              end if
              dx1 = ii*2*(sim_xmin - (sim_xmin+sim_xmax)/2)
              dx2 = ii*2*(sim_xmax + (sim_xmin+sim_xmax)/2)
              dy1 = ii*2*(sim_ymin - (sim_ymin+sim_ymax)/2)
              dy2 = ii*2*(sim_ymax + (sim_ymin+sim_ymax)/2)
              xi1 = (xx - dx1)*cos(rotangx) + yy*sin(rotangx)
              yi1 = -(xx - dx1)*sin(rotangx) + yy*cos(rotangx)
              zi1 = zz
              xi2 = (xx - dx2)*cos(rotangx) + yy*sin(rotangx)
              yi2 = -(xx - dx2)*sin(rotangx) + yy*cos(rotangx)
              zi2 = zz
              xi3 = xx*cos(rotangy) + (yy - dy1)*sin(rotangy)
              yi3 = -xx*sin(rotangy) + (yy - dy1)*cos(rotangy)
              zi3 = zz
              xi4 = xx*cos(rotangy) + (yy - dy2)*sin(rotangy)
              yi4 = -xx*sin(rotangy) + (yy - dy2)*cos(rotangy)
              zi4 = zz
              xi5 = xrot
              yi5 = yrot
              zi5 = zz - ii*(2*sim_zmin - (sim_zmin+sim_zmax)/2)
              xi6 = xrot
              yi6 = yrot
              zi6 = zz - ii*(2*sim_zmax + (sim_zmin+sim_zmax)/2)

              !! Add "image sources" which will impose the Neumann no-flux boundary condition
              solnData(TEMP_VAR,i,j,k) = solnData(TEMP_VAR,i,j,k) + &
                         tempInit/((4.*PI*tnow)**(3./2.)*sqrt(chi_perp*chi_par*chi_perp))*&
                           exp(-xi1**2./(4.*chi_par*tnow) - yi1**2./(4.*chi_perp*tnow) - zi1**2./(4.*chi_perp*tnow)) + &
                         tempInit/((4.*PI*tnow)**(3./2.)*sqrt(chi_perp*chi_par*chi_perp))*&
                           exp(-xi2**2./(4.*chi_par*tnow) - yi2**2./(4.*chi_perp*tnow) - zi2**2./(4.*chi_perp*tnow)) + &
                         tempInit/((4.*PI*tnow)**(3./2.)*sqrt(chi_perp*chi_par*chi_perp))*&
                           exp(-xi3**2./(4.*chi_par*tnow) - yi3**2./(4.*chi_perp*tnow) - zi3**2./(4.*chi_perp*tnow)) + &
                         tempInit/((4.*PI*tnow)**(3./2.)*sqrt(chi_perp*chi_par*chi_perp))*&
                           exp(-xi4**2./(4.*chi_par*tnow) - yi4**2./(4.*chi_perp*tnow) - zi4**2./(4.*chi_perp*tnow)) + &
                         tempInit/((4.*PI*tnow)**(3./2.)*sqrt(chi_perp*chi_par*chi_perp))*&
                           exp(-xi5**2./(4.*chi_par*tnow) - yi5**2./(4.*chi_perp*tnow) - zi5**2./(4.*chi_perp*tnow)) + &
                         tempInit/((4.*PI*tnow)**(3./2.)*sqrt(chi_perp*chi_par*chi_perp))*&
                           exp(-xi6**2./(4.*chi_par*tnow) - yi6**2./(4.*chi_perp*tnow) - zi6**2./(4.*chi_perp*tnow))
           end do
#endif

           !! Simpler profile used for debugging
!           if (xx > -0.1 .and. xx < 0.1 .and. yy > -0.1 .and. yy < 0.1 .and. zz > -0.1 .and. zz < 0.1) then
!              solnData(TEMP_VAR,i,j,k) = tempInit
!           else
!              solnData(TEMP_VAR,i,j,k) = 100.0
!           end if


#ifdef TELE_VAR
           solnData(TELE_VAR,i,j,k)  = solnData(TEMP_VAR,i,j,k)
#endif
#ifdef TION_VAR
           solnData(TION_VAR,i,j,k)  = solnData(TEMP_VAR,i,j,k)
#endif
#ifdef TRAD_VAR
           solnData(TRAD_VAR,i,j,k)  = solnData(TEMP_VAR,i,j,k)
#endif
           solnData(VELX_VAR,i,j,k)  = 0.0
           solnData(VELY_VAR,i,j,k)  = 0.0
           solnData(VELZ_VAR,i,j,k)  = 0.0
           solnData(MAGX_VAR,i,j,k)  = bxInit
           solnData(MAGY_VAR,i,j,k)  = byInit
           solnData(MAGZ_VAR,i,j,k)  = bzInit

#if NFACE_VARS > 0
           if (sim_killdivb) then
              facexData(MAG_FACE_VAR,i,j,k) = bxInit
              faceyData(MAG_FACE_VAR,i,j,k) = byInit
              if (NDIM == 3) facezData(MAG_FACE_VAR,i,j,k) = bzInit
           endif
#endif

           solnData(DIVB_VAR,i,j,k)  = 0.
           solnData(MAGP_VAR,i,j,k)  = 0.5*(solnData(MAGX_VAR,i,j,k) **2 &
                                          + solnData(MAGY_VAR,i,j,k) **2 &
                                          + solnData(MAGZ_VAR,i,j,k) **2)

           solnData(GAMC_VAR,i,j,k)=sim_gamma
           solnData(GAME_VAR,i,j,k)=sim_gamma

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
