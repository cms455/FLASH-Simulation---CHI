!!****if* source/Simulation/SimulationMain/radflaHD/BondiAccretion/Simulation_initBlock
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
!! DESCRIPTION
!!
!! Initial conditions for Core Collapse SN problem
!!
!! ARGUMENTS
!!
!!  blockID - my block number
!!
!!***
subroutine Simulation_initBlock(blockId)

  use Simulation_data
  use Driver_interface, ONLY : Driver_abortFlash
  use Grid_interface, ONLY : Grid_getBlkIndexLimits, &
       Grid_getCellCoords, Grid_getDeltas, Grid_getBlkPtr, &
       Grid_releaseBlkPtr, Grid_getGeometry, Grid_renormAbundance
  use Eos_interface, ONLY : Eos_wrapped, Eos_getAbarZbar, Eos!, Eos_nucOneZone
!  use Multispecies_interface, ONLY : Multispecies_getSumFrac,  Multispecies_getSumInv
  use RadTrans_interface, ONLY: RadTrans_mgdEfromT
  use sim_interface, ONLY: sim_computeAnaBondi

  implicit none

#include "constants.h"
#include "Flash.h"
#include "Eos.h"
#include "Multispecies.h"

  integer, intent(IN) :: blockID


  real, pointer, dimension(:,:,:,:) :: solnData
  real, allocatable, dimension(:) :: xCenter, xLeft, xRight
  real, allocatable, dimension(:) :: yCenter, yLeft, yRight
  real, allocatable, dimension(:) :: zCenter, zLeft, zRight
  real, dimension(MDIM) :: delta
  real :: dx, dy, dz

  real, dimension(EOS_NUM) :: eosData
  real, dimension(NSPECIES) :: massFrac

  integer,dimension(LOW:HIGH,MDIM)::blkLimits,blkLimitsGC
  integer :: iSize, jSize, kSize
  integer :: iSizeGC, jSizeGC, kSizeGC
  integer :: ilo, ihi

  integer :: ivar, meshGeom
  integer  ::  jlo, jhi
  integer  ::  n

  real     ::  dens, temp, pres, He4, C12, N14, O16,velx,vely
  real     ::  Ne20,pi,arad,eint
  real     ::  Fe56, Neut, H1,tot

  real :: angle, rho_wind
  real :: dxx_sub, dyy_sub, dzz_sub
  integer :: i, j, k, ii, jj, kk
  integer :: istat
  integer, dimension(MDIM) :: axis

  real :: vol, sum, suminv
  real :: rcc, r_xy, rcc_sub, v_xy
  real :: var_interp, var_sum, vtot
  real :: xcc_sub, ycc_sub, zcc_sub
  real :: abar,zbar,sumY,Ye,Ye0

  real :: temp0,xEner,pres0,xEntr,xdedt,xdpderho,xMuNu,xXp,xXn,xXa,xXh
  real :: dTdp, temp1
  integer :: iter
  real :: sign
  real :: bombRad,rinner,router,shelldens,ExpEner
  logical :: shellcond,coremass,bombRadIn,shelltempfac
  real :: tion,tele,trad,tradActual

  call Grid_getBlkIndexLimits(blockID,blkLimits,blkLimitsGC)
  iSizeGC = blkLimitsGC(HIGH,IAXIS)-blkLimitsGC(LOW,IAXIS)+1
  jSizeGC = blkLimitsGC(HIGH,JAXIS)-blkLimitsGC(LOW,JAXIS)+1
  kSizeGC = blkLimitsGC(HIGH,KAXIS)-blkLimitsGC(LOW,KAXIS)+1

  iSize = blkLimits(HIGH,IAXIS)-blkLimits(LOW,IAXIS)+1
  jSize = blkLimits(HIGH,JAXIS)-blkLimits(LOW,JAXIS)+1
  kSize = blkLimits(HIGH,KAXIS)-blkLimits(LOW,KAXIS)+1

  ilo = blkLimits(LOW,IAXIS)
  ihi = blkLimits(HIGH,IAXIS)

  !! allocate all needed space
  allocate(xCenter(iSizeGC),STAT=istat)
  allocate(xLeft(iSizeGC),STAT=istat)
  allocate(xRight(iSizeGC),STAT=istat)
  allocate(yCenter(jSizeGC),STAT=istat)
  allocate(yLeft(jSizeGC),STAT=istat)
  allocate(yRight(jSizeGC),STAT=istat)
  allocate(zCenter(kSizeGC),STAT=istat)
  allocate(zLeft(kSizeGC),STAT=istat)
  allocate(zRight(kSizeGC),STAT=istat)

  xCenter(:) = 0.e0
  yCenter(:) = 0.e0
  zCenter(:) = 0.e0

  call Grid_getDeltas(blockId, delta)
  dx = delta(IAXIS)
  dy = delta(JAXIS)
  dz = delta(KAXIS)

  call Grid_getBlkPtr(blockID,solnData,CENTER)
  call Grid_getGeometry(meshGeom)

  if (NDIM == 1 .OR. meshGeom == SPHERICAL) then

     call Grid_getCellCoords(IAXIS,blockID, CENTER, .true.,xCenter,iSizeGC)
     call Grid_getCellCoords(IAXIS,blockID,LEFT_EDGE, .true.,xLeft, iSizeGC)
     call Grid_getCellCoords(IAXIS,blockID,RIGHT_EDGE,.true.,xRight,iSizeGC)

     do k = blkLimits(LOW,KAXIS),blkLimits(HIGH,KAXIS)
        do j = blkLimits(LOW,JAXIS),blkLimits(HIGH,JAXIS)
           do i = blkLimits(LOW,IAXIS),blkLimits(HIGH,IAXIS)

              axis(IAXIS) = i
              axis(JAXIS) = j
              axis(KAXIS) = k

              !! Setup for Bondi Accretion test problem

              solnData(DENS_VAR,i,j,k) = sim_rho_vac 
              solnData(TEMP_VAR,i,j,k) = sim_t_vac
              solnData(VELX_VAR,i,j,k) = 0.0

#ifdef H1_SPEC
              solnData(H1_SPEC,i,j,k) = 1.0
#endif


#ifdef TION_VAR
              solnData(TION_VAR,i,j,k) = 0.; !tion
#endif

#ifdef TELE_VAR
              tele = solnData(TEMP_VAR,i,j,k)
              solnData(TELE_VAR,i,j,k) = tele
#endif

#ifdef TRAD_VAR
                trad = (1.6e+05*3.99e+33/(16.*PI*sim_sb*(xCenter(i))**2))**0.25
                trad = trad * sim_TradInitScaleFactor

                 solnData(TRAD_VAR,i,j,k) = trad
 
                 if (trad > 0.0) then
                    call RadTrans_mgdEfromT(blockId, axis, trad, tradActual)
                    solnData(TRAD_VAR,i,j,k) = tradActual    
                 end if
#endif

#if NDIM >= 2
              solnData(VELY_VAR,i,j,k) = 0.
#if NDIM == 3
              solnData(VELZ_VAR,i,j,k) = 0.
#endif
#endif

#if defined(VELA_VAR) && defined(DENA_VAR)
              call sim_computeAnaBondi(xCenter(i),solnData(VELA_VAR,i,j,k),solnData(DENA_VAR,i,j,k))
#endif

              ! Initialize hydro quantities to the analytical solution, if requested
              if (sim_initializeAnalytic) then
                 solnData(DENS_VAR,i,j,k) = solnData(DENA_VAR,i,j,k)
                 solnData(VELX_VAR,i,j,k) = solnData(VELA_VAR,i,j,k)
              end if

#if defined(ERDA_VAR) && defined(DENA_VAR)
              solnData(ERDA_VAR,i,j,k) =  1.6e+05*3.99e+33 &
                         /(4*PI*sim_speedlt*(xCenter(i))**2  &
                           * solnData(DENA_VAR,i,j,k))
#endif
#ifdef ERDD_VAR
              solnData(ERDD_VAR,i,j,k) =  0.0
#endif
#ifdef ERDQ_VAR
              solnData(ERDQ_VAR,i,j,k) =  1.0
#endif
#if defined(URDA_VAR)
              solnData(URDA_VAR,i,j,k) =  1.6e+05*3.99e+33 &
                         /(4*PI*sim_speedlt*(xCenter(i))**2 )
#endif
#ifdef URDD_VAR
              solnData(URDD_VAR,i,j,k) =  0.0
#endif
#ifdef URDQ_VAR
              solnData(URDQ_VAR,i,j,k) =  1.0
#endif
#if defined(FLLA_VAR) && defined(DENA_VAR)
              solnData(FLLA_VAR,i,j,k) = &
                   lamOfR( 1. / &
                           (0.5 * xCenter(i) * 0.4 * solnData(DENA_VAR,i,j,k))) &
                    * 3.0
#endif
#ifdef FLAD_VAR
              solnData(FLAD_VAR,i,j,k) =  0.0
#endif
#ifdef FLAQ_VAR
              solnData(FLAQ_VAR,i,j,k) =  1.0
#endif

#ifdef GPOT_VAR
              !  THis is necessary IF the gpot in the 1D model is positive...erroneously.
              solnData(GPOT_VAR,i,j,k) = min(-solnData(GPOT_VAR,i,j,k),solnData(GPOT_VAR,i,j,k))
#ifdef GPOL_VAR
              solnData(GPOL_VAR,i,j,k) = solnData(GPOT_VAR,i,j,k)
#endif
#endif

!! NOW RE-NORMALIZE ABUNDANCES
              
#ifdef FLASH_MULTISPECIES
              sum = 0.e0
              do n = SPECIES_BEGIN,SPECIES_END
                 solnData(n,i,j,k) = & 
                      max(sim_smallx, &
                      min(1.e0,solnData(n,i,j,k)))
                 sum = sum + solnData(n,i,j,k)
              enddo
              suminv = 1.e0 / sum
              do n = SPECIES_BEGIN, SPECIES_END
                 solnData(n,i,j,k) =  & 
                      max(sim_smallx, min(1.e0,suminv*&
                      solnData(n,i,j,k)))
              enddo
#endif

#ifdef SUMY_MSCALAR
                 call Eos_getAbarZbar(solnData(:,i,j,k),abar,zbar,sumY,Ye)
                 solnData(SUMY_MSCALAR,i,j,k) = sumY
                 solnData(YE_MSCALAR,i,j,k) = Ye
#endif
           enddo
        enddo
     enddo

  endif



  call Grid_releaseBlkPtr(blockID,solnData,CENTER)

  deallocate(xLeft)
  deallocate(xRight)
  deallocate(xCenter)
  deallocate(yLeft)
  deallocate(yRight)
  deallocate(yCenter)
  deallocate(zLeft)
  deallocate(zRight)
  deallocate(zCenter)

  return

contains
  real function lamOfR(R)
    real,intent(IN) :: R
    lamOfR = (2.+R) / (6. + 3.*R + R*R)
  end function lamOfR
end subroutine Simulation_initBlock


subroutine parabolic_interp(x,var,n,y_l,y_c,y_r,var_interp)
!
! Given a vector of coordinates, x, the size, n, and associated function
! values, var, take the zone edges and center (y_l, y_c, y_r), and return
! the parabolic interpolation to this.
!
! x(n)        coordinate values 
! var(n)      function values at x(n)
! n           size of x and var
!
! y_l         coordinate of left edge of the zone
! y_c         coordinate of center of the zone
! y_r         coordinate of right edge of the zone
! 
! var_interp  zone average value of the function in that zone, using 
!             a parabolic structure
!
  implicit none
      
  integer :: n
      
  real :: x(n), var(n)
  real :: y_l, y_c, y_r
      
  real :: var_interp

  real :: var_l, var_c, var_r, err_int

  integer, PARAMETER :: op = 2

  real, PARAMETER :: sixth = 1.e0/6.e0

  integer kat, tmp

! get the function value at the left edge of the zone
real :: entropy, dst, dsd

kat = 0

  if (y_l < x(1)) then  

! the x array is monotonic -- if we are below the minimum in x, then
! just set the index to the first value
     kat = 1
  else
     call ut_hunt(x,n,y_l,kat)
  endif

  kat = max(1, min(kat - op/2 + 1, n - op + 1))
  call ut_polint(x(kat),var(kat),op,y_l,var_l,err_int)

! get the function value at the center of the zone
  call ut_hunt(x,n,y_c,kat)
  kat = max(1, min(kat - op/2 + 1, n - op + 1))
  call ut_polint(x(kat),var(kat),op,y_c,var_c,err_int)

! get the function value at the right edge of the zone
  call ut_hunt(x,n,y_r,kat)
  kat = max(1, min(kat - op/2 + 1, n - op + 1))
  call ut_polint(x(kat),var(kat),op,y_r,var_r,err_int)

! construct the zone averaged value
  var_interp = (var_l + 4.e0*var_c + var_r)*sixth

  return
end subroutine parabolic_interp

