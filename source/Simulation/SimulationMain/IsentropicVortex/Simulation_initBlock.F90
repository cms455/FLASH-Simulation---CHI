!!****if* source/Simulation/SimulationMain/IsentropicVortex/Simulation_initBlock
!!
!!  NAME
!!    Simulation_initBlock
!!
!!  SYNOPSIS
!!    call Simulation_initBlock( integer(IN) :: blockID,
!!                               
!!
!!  DESCRIPTION
!!    Initialize fluid data for a specified block.
!!
!!    This version initializes conditions for the isentropic_vortex
!!    problem. Given a constant background state specified by
!!    density rho_o, pressure p_o, and velocity (u_o, v_o).
!!    Define the following perturbations:
!!     du = -y (vortex_strength/ (2 pi)) exp ((1 - r^2)/2)
!!     dv =  x (vortex_strength/ (2 pi)) exp ((1 - r^2)/2)
!!     dT = - ((gamma-1)/2) (vortex_strength/ (2 pi))^2 exp (1 - r^2)
!!    where x and y are the distance from the vortex center, and
!!    r^2 = x^2 + y^2
!!
!!    Then the conserved variables at time=0 are
!!     rho   = (T_o + dT)^(1/(gamma-1))
!!     rho u = rho (u_o + du)
!!     rho v = rho (v_o + dv)
!!     rho e = (rho^gamma)/(gamma-1) + rho (u^2 + v^2)/2
!!    
!!  ARGUMENTS
!!    blockID   --    The number of the block to initialize.
!!
!!  PARAMETERS
!!    rho_ambient       \
!!    p_ambient          | Background density, pressure, x- and y-velocity
!!    u_ambient          |
!!    v_ambient         /
!!
!!    vortex_strength   Vortex strength (beta in the reference);
!!                        see description
!!
!!    xctr              \ The coordinates of the vortex center
!!    yctr              / 
!!
!!    nx_subint         \ For estimating initial cell averages, the
!!    ny_subint         /  number of subintervals in x- and y-directions
!!
!!  USES
!!   logfile
!!   physical_constants: get_constant_from_db
!!   multifluid_database
!!   runtime_parameters
!!   dBase: nxb, nyb, nzb, nguard, ionmax, k2d, k3d, ndim,
!!    iHi_gc, jHi_gc, kHi_gc, dBasePropertyInteger, dBaseKeyNumber,
!!    dBaseSpecies, dBaseGetCoords, dBasePutData
!! 
!!  NOTES
!!    Reference:  Yee, Vinokur & Djomehri, J. Comp. Phys 162 
!!
!!***

subroutine Simulation_initBlock(blockID)

  use Simulation_data

  use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
                             Grid_getCellCoords, &
                             Grid_putPointData


  implicit none

#include "constants.h"
#include "Flash.h"

  ! compute the maximum length of a vector in each coordinate direction 
  ! (including guardcells)
  
  integer, intent(in) :: blockID
  

  integer :: i, j, k
  real :: xx, yy,  zz, xxL, xxR, yyL, yyR, zzR, zzL, dx, dy, dz
  real :: xi, yj, zk, r2
  real,allocatable, dimension(:) ::xCenter,xLeft,xRight,yCoord,zCoord,yLeft,yRight,zLeft,zRight
  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  integer :: sizeX,sizeY,sizeZ
  integer, dimension(MDIM) :: axis
  real :: rhoZone,  velxZone, velyZone, velzZone, presZone, & 
          enerZone, gameZone, ekinZone, eintZone, gamcZone, &
          cnrgZone
  real :: rhoPoint,  velxPoint, velyPoint, velzPoint, presPoint, & 
          enerPoint, gamePoint, ekinPoint, eintPoint, gamcPoint, &
          cnrgPoint
#ifdef FLASH_UHD_3T
  real :: pelePoint, pionPoint, pradPoint, &
          eelePoint, eionPoint, eradPoint, &
          celePoint, cionPoint, cradPoint
  real :: peleZone, pionZone, pradZone, &
          eeleZone, eionZone, eradZone, &
          celeZone, cionZone, cradZone
#endif  
  real :: dU, dT, eps, gam, T, ekin, eint
  logical :: gcell = .true.
  integer :: istat , ipt, jpt, kpt, NquadPts
  real, allocatable, dimension(:) :: quad_wgt, quad_pts
  !params for numerical integration
  !1 quadrature point for now
  NquadPts = 3
  allocate(quad_wgt(NquadPts))
  allocate(quad_pts(NquadPts))
  quad_wgt = (/ 5., 8., 5. /)/18.
  quad_pts = (/ -1., 0., 1. /)*0.5*sqrt(3./5.)
  
  ! get the integer index information for the current block
  call Grid_getBlkIndexLimits(blockId,blkLimits,blkLimitsGC)
  
  sizeX = blkLimitsGC(HIGH,IAXIS)
  sizeY = blkLimitsGC(HIGH,JAXIS)
  sizeZ = blkLimitsGC(HIGH,KAXIS)
  allocate(xLeft(sizeX),stat=istat)
  allocate(xRight(sizeX),stat=istat)
  allocate(yLeft(sizeY),stat=istat)
  allocate(yRight(sizeY),stat=istat)
  allocate(zLeft(sizeZ),stat=istat)
  allocate(zRight(sizeZ),stat=istat)
  allocate(xCenter(sizeX),stat=istat)
  allocate(yCoord(sizeY),stat=istat)
  allocate(zCoord(sizeZ),stat=istat)
  xCenter = 0.0
  xLeft = 0.0
  xRight = 0.0
  yCoord = 0.0
  zCoord = 0.0
  yLeft = 0.0
  yRight = 0.0
  zLeft = 0.0
  zRight = 0.0
  if (NDIM == 3) then
     call Grid_getCellCoords&
          (KAXIS, blockId, CENTER,gcell, zCoord, sizeZ)
     call Grid_getCellCoords(IAXIS, blockId, LEFT_EDGE, gcell, zLeft, sizeZ)
     call Grid_getCellCoords(IAXIS, blockId, RIGHT_EDGE, gcell, zRight, sizeZ)
  end if
  if (NDIM >= 2) then
     call Grid_getCellCoords&
          (JAXIS, blockId, CENTER,gcell, yCoord, sizeY)
     call Grid_getCellCoords(IAXIS, blockId, LEFT_EDGE, gcell, yLeft, sizeY)
     call Grid_getCellCoords(IAXIS, blockId, RIGHT_EDGE, gcell, yRight, sizeY)
  end if

  call Grid_getCellCoords(IAXIS, blockId, LEFT_EDGE, gcell, xLeft, sizeX)
  call Grid_getCellCoords(IAXIS, blockId, CENTER, gcell, xCenter, sizeX)
  call Grid_getCellCoords(IAXIS, blockId, RIGHT_EDGE, gcell, xRight, sizeX)

!------------------------------------------------------------------------------

! Loop over cells in the block.  For each, compute the physical position of 
! its left and right edge and its center as well as its physical width.  
! Then decide which side of the initial discontinuity it is on and initialize 
! the hydro variables appropriately.
  !some useful constants
  eps = 5./(2.*PI)
  gam = sim_gamma

  do k = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
     
     ! get the coordinates of the cell center in the z-direction
     zz = zCoord(k) !- sim_zCtrTrue
     zzL = zLeft(k)
     zzR = zRight(k)
     dz = zzR - zzL
     do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
        
        ! get the coordinates of the cell center in the y-direction
        yy = yCoord(j) - sim_yCtrTrue
        yyL = yLeft(j)
        yyR = yRight(j)
        dy = yyR - yyL
        do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)
           ! get the cell center, left, and right positions in x
           xx  = xCenter(i) - sim_xCtrTrue
           xxL = xLeft(i)
           xxR = xRight(i)
           dx = xxR - xxL
           !initialize cons vars to 0
           rhoZone = 0.
           velxZone = 0.
           velyZone = 0.
           velzZone = 0.
           presZone = 0.
           eintZone = 0.
           enerZone = 0.
#ifdef FLASH_UHD_3T
           celeZone = 0.
           cionZone = 0.
           cradZone = 0.
           eeleZone = 0.
           eionZone = 0.
           eradZone = 0.
           peleZone = 0.
           pionZone = 0.
           pradZone = 0.
#endif           
           !calculate prim vars here
           !loop over quadrature points
           do kpt = 1, NquadPts
              do jpt = 1, NquadPts
                 do ipt = 1, NquadPts
                    xi = xx + quad_pts(ipt)*dx 
                    yj = yy + quad_pts(jpt)*dy 
                    zk = zz + quad_pts(kpt)*dz
                    r2 = xi*xi + yj*yj !distance from axis of vortex

                    dU = eps*EXP(0.5*(1.-r2))
                    dT = -0.5*(gam-1.)*eps*eps*EXP(1.-r2)/gam
                    T = 1. + dT
                    rhoPoint  = T**(1./(gam-1.))
                    velxPoint = sim_uambient - yj*dU
                    velyPoint = sim_vambient + xi*dU
                    presPoint = rhoPoint*T

                    !gam = 5./3.
!!$                    rhoPoint  = 1. + EXP(-r2)
!!$                    velxPoint = -1.
!!$                    velyPoint = 1.
!!$                    presPoint = 1./gam

                    !convert to conservative variables
                    !momxPoint = velxPoint*rhoPoint
                    !momyPoint = velyPoint*rhoPoint

                    ekin = 0.5*rhoPoint*(velxPoint**2 + velyPoint**2)
                    eint = presPoint/(gam-1.)
                    cnrgPoint = ekin + eint
                    enerPoint = cnrgPoint/rhoPoint
                    eintPoint = eint/rhoPoint

                   

                    

#ifdef FLASH_UHD_3T
                    pelePoint = sim_fracPele*presPoint
                    pionPoint = sim_fracPion*presPoint
                    pradPoint = sim_fracPrad*presPoint
                    
                    eelePoint = pelePoint / (sim_gammaEle - 1.0) / rhoPoint
                    eionPoint = pionPoint / (sim_gammaIon - 1.0) / rhoPoint
                    eradPoint = 3.*pradPoint/rhoPoint

                    eint = eelePoint + eionPoint + eradPoint
                    eint = eint*rhoPoint
                    cnrgPoint = ekin + eint
                    enerPoint = cnrgPoint/rhoPoint
                    eintPoint = eint/rhoPoint

                    eeleZone = eeleZone + quad_wgt(ipt)*quad_wgt(jpt)*quad_wgt(kpt)*eelePoint
                    eionZone = eionZone + quad_wgt(ipt)*quad_wgt(jpt)*quad_wgt(kpt)*eionPoint
                    eradZone = eradZone + quad_wgt(ipt)*quad_wgt(jpt)*quad_wgt(kpt)*eradPoint

                    peleZone = peleZone + quad_wgt(ipt)*quad_wgt(jpt)*quad_wgt(kpt)*pelePoint
                    pionZone = pionZone + quad_wgt(ipt)*quad_wgt(jpt)*quad_wgt(kpt)*pionPoint
                    pradZone = pradZone + quad_wgt(ipt)*quad_wgt(jpt)*quad_wgt(kpt)*pradPoint
#endif
                    enerZone = enerZone + quad_wgt(ipt)*quad_wgt(jpt)*quad_wgt(kpt)*enerPoint
                    eintZone = eintZone + quad_wgt(ipt)*quad_wgt(jpt)*quad_wgt(kpt)*eintPoint
                    !add to numerical integration over zone
                    rhoZone  = rhoZone  + quad_wgt(ipt)*quad_wgt(jpt)*quad_wgt(kpt)*rhoPoint
                    velxZone = velxZone + quad_wgt(ipt)*quad_wgt(jpt)*quad_wgt(kpt)*velxPoint
                    velyZone = velyZone + quad_wgt(ipt)*quad_wgt(jpt)*quad_wgt(kpt)*velyPoint
                    presZone = presZone + quad_wgt(ipt)*quad_wgt(jpt)*quad_wgt(kpt)*presPoint
                 end do
              end do
           end do
           axis(IAXIS) = i
           axis(JAXIS) = j
           axis(KAXIS) = k
!!$           rhoZone  =rhoPoint
!!$           momxZone =momxPoint
!!$           momyZone =momyPoint
!!$           cnrgZone =cnrgPoint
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
!!$           ekinZone = 0.5*(velxPoint*velxPoint +velyPoint*velyPoint + velzPoint*velzPoint)
!!$           eintZone = eint
           gameZone = gam
           gamcZone = gam

           !enerZone = cnrgZone/rhoZone
           enerZone = max(enerZone, 1.e-12)

           ! Store the variables in the current zone via the database put methods
           ! data is put stored one cell at a time with this call to Grid_putData           
           call Grid_putPointData(blockId, CENTER, DENS_VAR, EXTERIOR, axis, rhoZone)
           call Grid_putPointData(blockId, CENTER, PRES_VAR, EXTERIOR, axis, presZone)
           call Grid_putPointData(blockId, CENTER, VELX_VAR, EXTERIOR, axis, velxZone)
           call Grid_putPointData(blockId, CENTER, VELY_VAR, EXTERIOR, axis, velyZone)
           call Grid_putPointData(blockId, CENTER, VELZ_VAR, EXTERIOR, axis, 0.)
#ifdef ADAM_MSCALAR
           call Grid_putPointData(blockId, CENTER, ADAM_MSCALAR, EXTERIOR, axis, 1./rhoZone)
#endif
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
#ifdef EELE_VAR
           call Grid_putPointData(blockId, CENTER, EELE_VAR, EXTERIOR, axis, eeleZone)
           call Grid_putPointData(blockId, CENTER, EION_VAR, EXTERIOR, axis, eionZone)
           call Grid_putPointData(blockId, CENTER, ERAD_VAR, EXTERIOR, axis, eradZone)

           call Grid_putPointData(blockId, CENTER, PELE_VAR, EXTERIOR, axis, peleZone)
           call Grid_putPointData(blockId, CENTER, PION_VAR, EXTERIOR, axis, pionZone)
           call Grid_putPointData(blockId, CENTER, PRAD_VAR, EXTERIOR, axis, pradZone)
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
  deallocate(quad_wgt)
  deallocate(quad_pts)

 
  return
end subroutine Simulation_initBlock










