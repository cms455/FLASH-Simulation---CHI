!!****if* source/Simulation/SimulationMain/magnetoHD/unitTest/AnisoCond/Simulation_computeAnalytical
!!
!! NAME
!!
!!  Simulation_computeAnalytical
!!
!!
!! SYNOPSIS
!!
!!  call Simulation_computeAnalytical(integer(IN) :: blockID, 
!!                                    real(IN)    :: tcurr)
!!
!!
!!
!! DESCRIPTION
!!
!!  Compute an analytical solution.
!!
!!  This is simulation-dependent, there is no general implementation.
!! 
!! ARGUMENTS
!!
!!  blockID -        the number of the block to initialize
!!  tcurr   -        current time
!!
!! SIDE EFFECTS
!!
!!  The analytical solution is computed and stored in an appropriate slot
!!  (or slots) in the solution vector, UNK.
!!
!!***

subroutine Simulation_computeAnalytical(blockId, tcurr)

  use Simulation_data, ONLY : sim_tempinit, sim_rhoinit, sim_toff, sim_keV2kelvin, &
                              sim_bxinit, sim_byinit, sim_bzinit, &
                              sim_xmin, sim_xmax, sim_ymin, sim_ymax, sim_zmin, sim_zmax
  use Conductivity_interface, ONLY : Conductivity
  use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
    Grid_getCellCoords, Grid_putPointData, Grid_getBlkPtr, Grid_releaseBlkPtr
  use Driver_interface, ONLY: Driver_abortFlash

  implicit none

#include "constants.h"
#include "Flash.h"

  
  integer, intent(in) :: blockId
  real,    intent(in) :: tcurr

  real, pointer, dimension(:,:,:,:) :: solnData

  integer :: i, j, k, sizeX, sizeY, sizeZ, ii
  real :: xx, yy, zz, tempInit, bxInit, byInit, bzInit, chi_par, chi_perp, chi_cross
  real :: rotang, rotangx, rotangy, xrot, yrot, zrot, dx1, dx2, dy1, dy2
  real :: xi1, xi2, xi3, xi4, xi5, xi6, yi1, yi2, yi3, yi4, yi5, yi6, zi1, zi2, zi3, zi4, zi5, zi6
  real, allocatable, dimension(:) :: xCoord,yCoord,zCoord

  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  integer, dimension(MDIM) :: axis

  real :: tempZone, tnow
  real :: cond_zone(3), diff_coeff(3)
  real, parameter :: unusedTemperature = -1e20
  real, save :: unusedMassFrac(NSPECIES)
  
  logical :: gcell = .true.

  ! WE COULD dump some output to stdout listing the parameters.
  ! But currently we don't.
!!$   if (sim_meshMe == MASTER_PE) then
!!$1    format (1X, 1P, 4(A7, E13.7, :, 1X))
!!$2    format (1X, 1P, 2(A7, E13.7, 1X), A7, I13)
!!$  endif

  ! get the coordinate information for the current block from the database
  call Grid_getBlkIndexLimits(blockId,blkLimits,blkLimitsGC)
  sizeX = blkLimitsGC(HIGH,IAXIS)
  sizeY = blkLimitsGC(HIGH,JAXIS)
  sizeZ = blkLimitsGC(HIGH,KAXIS)
  allocate(xCoord(sizeX))
  allocate(yCoord(sizeY))
  allocate(zCoord(sizeZ))
  xCoord  = 0.0
  yCoord  = 0.0
  zCoord  = 0.0

  if (NDIM == 3) call Grid_getCellCoords(KAXIS, blockId, CENTER,gcell, zCoord, sizeZ)
  if (NDIM >= 2) call Grid_getCellCoords(JAXIS, blockId, CENTER,gcell, yCoord, sizeY)
  call Grid_getCellCoords(IAXIS, blockId, CENTER, gcell, xCoord, sizeX)

  ! Convert units
  tempInit = sim_tempinit*sim_keV2kelvin   ! keV --> K
  bxInit = sim_bxinit*1.e4/sqrt(4*PI)   ! T --> G
  byInit = sim_byinit*1.e4/sqrt(4*PI)   ! T --> G
  bzInit = sim_bzinit*1.e4/sqrt(4*PI)   ! T --> G

  rotang = atan2(byInit,bxInit)

  ! The solution assumes the 'initial' Gaussian is at t=toff
  ! so we need to offset the current simulation time
  tnow = sim_toff + tcurr

  call Grid_getBlkPtr(blockID,solnData,CENTER)

!------------------------------------------------------------------------------
! Loop over cells in the block.  For each, compute the physical position of 
!  the state using an exact solution.

  do k = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
     
     ! get the coordinates of the cell center in the z-direction
     zz  = zCoord(k)

     do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
        
        ! get the coordinates of the cell center in the y-direction
        yy  = yCoord(j)  
              
        do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)
           xx  = xCoord(i)

           xrot = xx*cos(rotang) + yy*sin(rotang)   !! the rotated x-coordinate is in direction parallel to B-field
           yrot = -xx*sin(rotang) + yy*cos(rotang)   !! the rotated y-coordinate is in direction perpendicular to B-field

           axis(IAXIS) = i
           axis(JAXIS) = j
           axis(KAXIS) = k

           call Conductivity(solnData, cond_zone, diff_coeff, 2)
           chi_par = diff_coeff(1)
           chi_perp = diff_coeff(2)
           chi_cross = diff_coeff(3)


           !! The 2D run uses the rotated coordinates, will work with UG or AMR
#if NDIM == 2
           tempZone = tempInit/((4.*PI*tnow)*sqrt(chi_par*chi_perp))*&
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
              tempZone = tempZone + tempInit/((4.*PI*tnow)*sqrt(chi_par*chi_perp))*&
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
           tempZone = tempInit/((4.*PI*tnow)**(3./2.)*sqrt(chi_perp*chi_par*chi_perp))*&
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
              tempZone = tempZone + tempInit/((4.*PI*tnow)**(3./2.)*sqrt(chi_perp*chi_par*chi_perp))*&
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

           call Grid_putPointData(blockId, CENTER, TMPA_VAR, EXTERIOR, axis, tempZone)

        enddo
     enddo
  enddo
  deallocate(xCoord,yCoord,zCoord)
  call Grid_releaseBlkPtr(blockID,solnData,CENTER)
   
  return

end subroutine Simulation_computeAnalytical
