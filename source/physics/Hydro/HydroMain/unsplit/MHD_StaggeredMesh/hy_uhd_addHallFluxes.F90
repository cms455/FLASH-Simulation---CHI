!!****if* source/physics/Hydro/HydroMain/unsplit/MHD_StaggeredMesh/hy_uhd_addHallFluxes
!!
!! NAME
!!
!!  hy_uhd_addHallFluxes
!!
!!
!! SYNOPSIS
!!
!!  hy_uhd_addHallFluxes(blockID,blkLimitsGC,ix,iy,iz,sweepDir)
!!
!!  hy_uhd_addHallFluxes(integer(IN) :: blockID,
!!                            integer(IN) :: blkLimitsGC(LOW:HIGH,MDIM),
!!                            integer(IN) :: ix,
!!                            integer(IN) :: iy,
!!                            integer(IN) :: iz,
!!                            real(INOUT)    :: Flux,
!!                            integer(IN) :: sweepDir)
!!
!!
!! DESCRIPTION
!!
!!  Adds hall flux contributions to total MHD fluxes
!!
!!
!! ARGUMENTS
!!
!!  blockID     - a local blockID
!!  blkLimitsGC - an array that holds the lower and upper indices of the section 
!!                of block with the guard cells 
!!  ix,iy,iz    - indices of the line along which the sweep is made
!!  Flux        - array containing MHD fluxes
!!  sweepDir    - direction of sweep
!!
!!***

!!REORDER(4): U

#include "constants.h"
#include "Flash.h"
#include "UHD.h"

#ifdef FLASH_MULTISPECIES
#include "Multispecies.h"
#endif

Subroutine hy_uhd_addHallFluxes(blockID,blkLimitsGC,ix,iy,iz,Flux,sweepDir)

  use Grid_interface, ONLY : Grid_getBlkPtr, &
                             Grid_releaseBlkPtr, &
                             Grid_getDeltas, &
                             Grid_getCellCoords
                             
  use hy_slopeLimiters, ONLY : mc, &
                                   minmod, &
                                   vanLeer, &
                                   signum, &
                                   get_upwind

  use Hydro_data, ONLY: hy_geometry, &
                        hy_conserveAngField, &
                        hy_avogadro, &
                        hy_qele, &
                        hy_boltz, &
                        hy_hbar, &
                        hy_mele, &
                        hy_cfl, &
                        hy_useHall, &
                        hy_useCrossMagRes, &
                        hy_useHall_limMode

  use Eos_interface,  ONLY : Eos_getAbarZbar
  
  use MagneticResistivity_interface, ONLY : MagneticResistivity
  use hy_uhd_interface, ONLY : hy_uhd_getFaceCurrents
  use PlasmaState_interface, ONLY : PlasmaState_logLambda, PlasmaState_tau
#ifdef FLASH_MULTISPECIES
  use Multispecies_interface, ONLY: Multispecies_getSumFrac
#else
  use Eos_data, ONLY : eos_singleSpeciesZ
#endif
 
  use Driver_data, ONLY : dr_dt
 
 implicit none

  !! Argument List ----------------------------------------------------------
  integer, INTENT(IN) :: blockID,ix,iy,iz
  integer, dimension(LOW:HIGH,MDIM),intent(IN) :: blkLimitsGC 
  real, dimension(HY_VARINUM), intent(INOUT) :: Flux
  integer, INTENT(IN) :: sweepDir

    !! ----------------------------------------------------------------------
  real, dimension(MDIM) :: del
  real    :: idx,idy,idz
  real, pointer, dimension(:,:,:,:) :: U
  real :: facU(NUNK_VARS)
  logical :: oneTemp 
  real :: inv_dVr   !! 2/(rp*abs(rp) - rm*abs(rm))
#ifdef FIXEDBLOCKSIZE  
  real, dimension(GRID_IHI_GC) :: xCenter  
#else  
  real, dimension(blkLimitsGC(HIGH,IAXIS)) :: xCenter  
#endif   

  real :: ye, sumY
  real :: nele, tele, tion, nion, mion, tau, omega, chi, zbar
  real :: zfullFrac, zfull, z2fullFrac, z2full, zeff, llee, llei
  integer :: tempVar, tionVar
  real :: Ex, Ey, Ez
  real :: Bx, By, Bz, Bmag, facBx, facBy, facBz
  real :: etaparUnused, etacross, facVhall
  real :: VhallX, VhallY, VhallZ
  real :: abar
  real :: dB_left, dB_right, dB_lim
  real :: jx, jy, jz
  integer :: sweepDirLoc, ixLoc, iyLoc, izLoc
  integer, dimension(LOW:HIGH,MDIM) :: blkLimitsGCLoc 

  if(.not. hy_useHall) return

  if (hy_useHall .and. (hy_geometry == CYLINDRICAL) .and. (.not.hy_conserveAngField)) then
    print *, "[hy_uhd_addHallFluxes]: Hall works only with hy_conserveAngField=TRUE. Hall effect turned off." 
    return
  end if

  oneTemp = .false.

#ifdef FLASH_3T
  tempVar = TELE_VAR
  tionVar = TION_VAR
#else
  tempVar = TEMP_VAR
  tionVar = TEMP_VAR
#endif

  !! Get deltas
  call Grid_getDeltas(blockID,del)

  idx=1./del(DIR_X)
  if (NDIM >= 2) then
     idy=1./del(DIR_Y)
     if (NDIM == 3) then
        idz=1./del(DIR_Z)
     endif
  endif

  !! Get pointer
  call Grid_getBlkPtr(blockID,U,CENTER)

  !! Get cell x-coords for this block  
  if (hy_geometry /= CARTESIAN) then
     call Grid_getCellCoords(IAXIS,blockID, CENTER,.true.,xCenter, blkLimitsGC(HIGH,IAXIS))
  endif

  
  !! Get face-valued state facU
  select case(sweepDir)
  case(DIR_X)
     !! face-centered quantities at (ix-1/2,iy,iz)
     facU(:) = (U(:,ix,iy,iz) + U(:,ix-1,iy,iz))*0.5
  case(DIR_Y)
     !! face-centered quantities at (ix,iy-1/2,iz)
     facU(:) = (U(:,ix,iy,iz) + U(:,ix,iy-1,iz))*0.5
  case(DIR_Z)
     !! face-centered quantities at (ix,iy,iz-1/2)
     facU(:) = (U(:,ix,iy,iz) + U(:,ix,iy,iz-1))*0.5
  end select


  !! Get coefficients, which is independent of geometry
  if (.not. oneTemp) then
    call Eos_getAbarZbar(facU(:), Ye=ye, sumY=sumY)
    nele = ye * hy_avogadro * facU(DENS_VAR)
  else
    nele = facU(DENS_VAR)
  endif
  tele = facU(tempVar)
  tion = facU(tionVar)
  zbar = ye/sumY
  abar = 1.0/sumY
  nion = nele/zbar
  mion = abar / hy_avogadro
  call PlasmaState_logLambda(ELE_ELE, tele, tion, nele, mion, zbar, llee)
  call PlasmaState_logLambda(ELE_ION, tele, tion, nele, mion, zbar, llei)

#ifdef FLASH_MULTISPECIES
  !! These are "full" values (i.e., average atomic number, not ionization state)
  call Multispecies_getSumFrac(Z,zfullFrac,facU(SPECIES_BEGIN:SPECIES_END))
  zfull = abar*zfullFrac
  call Multispecies_getSumFrac(Z2,z2fullFrac,facU(SPECIES_BEGIN:SPECIES_END))
  z2full = abar*z2fullFrac
#else
  zfull = eos_singleSpeciesZ 
  z2full = zfull**2
#endif
  zeff = (z2full*llei)/(zfull*llee)

  facBx = facU(MAGX_VAR)
  facBy = facU(MAGY_VAR)
  facBz = facU(MAGZ_VAR)
  Bmag = sqrt(dot_product(facU(MAGX_VAR:MAGZ_VAR),facU(MAGX_VAR:MAGZ_VAR)))

  call PlasmaState_tau(ELE_ION, tele, llei, zbar, nion, tau)
  omega = hy_qele*Bmag/hy_mele
  chi = omega*tau

  if (hy_useCrossMagRes) then
     call MagneticResistivity(facU, etaparUnused, resCross=etacross)
  else
     etacross = 0.0
  endif

  !! Calculate current j (geometry-dependent)
  sweepDirLoc = sweepDir
  ixLoc = ix
  iyLoc = iy
  izLoc = iz
  blkLimitsGCLoc = blkLimitsGC
  if (hy_geometry == CARTESIAN) then
     call hy_uhd_getFaceCurrents(U,blkLimitsGCLoc,ixLoc,iyLoc,izLoc,sweepDirLoc,idx,idy,idz,jx,jy,jz,skipFl=.true.)
  elseif (hy_geometry == CYLINDRICAL) then
     call hy_uhd_getFaceCurrents(U,blkLimitsGCLoc,ixLoc,iyLoc,izLoc,sweepDirLoc,idx,idy,idz,jx,jy,jz,xCenter,skipFl=.true.)
  endif


  !! Calculate vhall
  !! vhall = -j/(qele*nele) - etacross/chi * j/(qele*nele)
  !! The etacross returned from call to MagneticResistivity is really etacross/chi as
  !! a diffusion coefficient, multiply by factors to make it dimensionless and simplify
  VhallX = -jx/(hy_qele*nele) - etacross*hy_qele*tau/hy_mele * jx
  VhallY = -jy/(hy_qele*nele) - etacross*hy_qele*tau/hy_mele * jy
  VhallZ = -jz/(hy_qele*nele) - etacross*hy_qele*tau/hy_mele * jz


  !! Calculate fluxes (somewhat independent of geometry)
  !! In Cartesian, we have
  !! dB/dt = -curlE = -(dEz/dy - dEy/dz) xhat
  !!                  -(dEx/dz - dEz/dx) yhat
  !!                  -(dEy/dx - dEx/dy) zhat
  !! 2D example: dBx/dt + dEz/dy = 0

  !! In cylindrical, there is an additional minus sign for the fluxes
  !! because the cross product from curlE flips signs
  !! dB/dt = - curlE = -(1/r*dEy/dz - dEz/dy) xhat
  !!                  -1/r*(drEz/dx - dEx/dz) yhat
  !!                  -    (dEx/dy  - dEy/dx) zhat
  !! 2D example: dBr/dt - dEz/dy = 0
                           
  select case(sweepDir)
  case(DIR_X) !!! Here we need Ey and Ez
     Ex = 0.0
     Ey = 0.0
     Ez = 0.0

#if (0)
     !!! Upwinding transverse transport of magnetic field (limited piecewise linear recon)...
     Bx = facBx  !! Bx is not upwinded
     if (VhallX .GT. 0.) then
        !! Bz mag field
        dB_left = (U(MAGZ_VAR,ix-1,iy,iz) - U(MAGZ_VAR,ix-2,iy,iz))*idx
        dB_right = (U(MAGZ_VAR,ix,iy,iz) - U(MAGZ_VAR,ix-1,iy,iz))*idx
        dB_lim = minmod(dB_left,dB_right)
        Bz = U(MAGZ_VAR,ix-1,iy,iz) + 0.5*dB_lim/idx
        !! By mag field
        dB_left = (U(MAGY_VAR,ix-1,iy,iz) - U(MAGY_VAR,ix-2,iy,iz))*idx
        dB_right = (U(MAGY_VAR,ix,iy,iz) - U(MAGY_VAR,ix-1,iy,iz))*idx
        dB_lim = minmod(dB_left,dB_right)
        By = U(MAGY_VAR,ix-1,iy,iz) + 0.5*dB_lim/idx        
     else
        !! Bz mag field
        dB_left = (U(MAGZ_VAR,ix,iy,iz) - U(MAGZ_VAR,ix-1,iy,iz))*idx
        dB_right = (U(MAGZ_VAR,ix+1,iy,iz) - U(MAGZ_VAR,ix,iy,iz))*idx
        dB_lim = minmod(dB_left,dB_right)
        Bz = U(MAGZ_VAR,ix,iy,iz) - 0.5*dB_lim/idx
        !! By mag field
        dB_left = (U(MAGY_VAR,ix,iy,iz) - U(MAGY_VAR,ix-1,iy,iz))*idx
        dB_right = (U(MAGY_VAR,ix+1,iy,iz) - U(MAGY_VAR,ix,iy,iz))*idx
        dB_lim = minmod(dB_left,dB_right)
        By = U(MAGY_VAR,ix,iy,iz) - 0.5*dB_lim/idx        
     endif
#endif

     !! Not upwinding
     Bx = facBx
     By = facBy
     Bz = facBz

     !! In cylindrical, -vhall x B is different, just like the other cross products
     !! E = -vhall x B
     if (hy_useHall_limMode) then
        if (hy_geometry == CARTESIAN) then
           Ey = -(-VhallX*Bz)
           Ez = -(VhallX*By)
        elseif (hy_geometry == CYLINDRICAL) then
           Ey = -(VhallX*Bz)
           Ez = -(-VhallX*By)
        endif
     else
        if (hy_geometry == CARTESIAN) then
           Ey = -(VhallZ*Bx - VhallX*Bz)
           Ez = -(VhallX*By - VhallY*Bx)
        elseif (hy_geometry == CYLINDRICAL) then
           Ey = -(VhallX*Bz - VhallZ*Bx)
           Ez = -(VhallY*Bx - VhallX*By)
        endif
     endif


#ifdef SHOK_VAR   
     if(U(SHOK_VAR,ix,iy,iz) < 0.5 .and. U(SHOK_VAR,ix-1,iy,iz) < 0.5 ) then
#endif   

     !! Remember, fluxes have an additional minus sign in cylindrical geometry
     !! because the curlE switches the signs of the cross products
     if (hy_geometry == CARTESIAN) then
        Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) + Ey  !!!! z-component of the xflux (Induction equation)
        Flux(F07MAGY_FLUX) = Flux(F07MAGY_FLUX) - Ez  !!!! y-component of the xflux (Induction equation)
        Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + Ey*Bz - Ez*By !!!! x-component of the Poynting vector (Total energy equation)
     elseif (hy_geometry == CYLINDRICAL) then
        if (hy_conserveAngField) then
           Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) - Ey !!!! z-component of the xflux (Induction equation)
                                                        !!!! this is still NOT added as a source if not conserveAngField (TODO?)
        endif
        Flux(F07MAGY_FLUX) = Flux(F07MAGY_FLUX) + Ez  !!!! y-component of the xflux (Induction equation)
        Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) - Ey*Bz + Ez*By !!!! x-component of the Poynting vector (Total energy equation)
     endif

#ifdef SHOK_VAR   
      endif
#endif   

  case(DIR_Y) !!! Here we need Ex and Ez
     Ex = 0.0
     Ey = 0.0
     Ez = 0.0

#if (0)
     !!! Upwinding transverse transport of magnetic field (limited piecewise linear recon)...
     By = facBy  !! By is not upwinded
     if (VhallY .GT. 0.) then
        !! Bz mag field
        dB_left = (U(MAGZ_VAR,ix,iy-1,iz) - U(MAGZ_VAR,ix,iy-2,iz))*idy
        dB_right = (U(MAGZ_VAR,ix,iy,iz) - U(MAGZ_VAR,ix,iy-1,iz))*idy
        dB_lim = minmod(dB_left,dB_right)
        Bz = U(MAGZ_VAR,ix,iy-1,iz) + 0.5*dB_lim/idy
        !! Bx mag field
        dB_left = (U(MAGX_VAR,ix,iy-1,iz) - U(MAGX_VAR,ix,iy-2,iz))*idy
        dB_right = (U(MAGX_VAR,ix,iy,iz) - U(MAGX_VAR,ix,iy-1,iz))*idy
        dB_lim = minmod(dB_left,dB_right)
        Bx = U(MAGX_VAR,ix,iy-1,iz) + 0.5*dB_lim/idy        
     else
        !! Bz mag field
        dB_left = (U(MAGZ_VAR,ix,iy,iz) - U(MAGZ_VAR,ix,iy-1,iz))*idy
        dB_right = (U(MAGZ_VAR,ix,iy+1,iz) - U(MAGZ_VAR,ix,iy,iz))*idy
        dB_lim = minmod(dB_left,dB_right)
        Bz = U(MAGZ_VAR,ix,iy,iz) - 0.5*dB_lim/idy
        !! Bx mag field
        dB_left = (U(MAGX_VAR,ix,iy,iz) - U(MAGX_VAR,ix,iy-1,iz))*idy
        dB_right = (U(MAGX_VAR,ix,iy+1,iz) - U(MAGX_VAR,ix,iy,iz))*idy
        dB_lim = minmod(dB_left,dB_right)
        Bx = U(MAGX_VAR,ix,iy,iz) - 0.5*dB_lim/idy        
     endif
#endif

     !! Not upwinding
     Bx = facBx
     By = facBy
     Bz = facBz

     !! In cylindrical, -vhall x B is different, just like the other cross products
     !! E = -vhall x B
     if (hy_useHall_limMode) then
        if (hy_geometry == CARTESIAN) then
           Ex = -(VhallY*Bz)
           Ez = -(-VhallY*Bx)
        elseif (hy_geometry == CYLINDRICAL) then
           Ex = -(-VhallY*Bz)
           Ez = -(VhallY*Bx)
        endif
     else
        if (hy_geometry == CARTESIAN) then
           Ex = -(VhallY*Bz - VhallZ*By)
           Ez = -(VhallX*By - VhallY*Bx)
        elseif (hy_geometry == CYLINDRICAL) then
           Ex = -(VhallZ*By - VhallY*Bz)
           Ez = -(VhallY*Bx - VhallX*By)
        endif
     endif


#ifdef SHOK_VAR 
     if(U(SHOK_VAR,ix,iy,iz) < 0.5 .and. U(SHOK_VAR,ix,iy-1,iz) < 0.5 ) then
#endif   

     !! Remember, fluxes have an additional minus sign in cylindrical geometry
     !! because the curlE switches the signs of the cross products
     if (hy_geometry == CARTESIAN) then
        Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) - Ex  !!!! z-component of the yflux (Induction equation)
        Flux(F06MAGX_FLUX) = Flux(F06MAGX_FLUX) + Ez  !!!! x-component of the yflux (Induction equation)
        Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + Ez*Bx - Ex*Bz !!!! y-component of the Poynting vector (Total energy equation)
     elseif (hy_geometry == CYLINDRICAL) then
        Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) + Ex  !!!! z-component of the yflux (Induction equation)
        Flux(F06MAGX_FLUX) = Flux(F06MAGX_FLUX) - Ez  !!!! x-component of the yflux (Induction equation)
        Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) - Ez*Bx + Ex*Bz !!!! y-component of the Poynting vector (Total energy equation)
     endif

#ifdef SHOK_VAR   
     endif
#endif   

  case(DIR_Z) !!! Here we need Ex and Ey
     Ex = 0.0
     Ey = 0.0
     Ez = 0.0

#if (0)
     !!! Upwinding transverse transport of magnetic field (limited piecewise linear recon)...
     Bz = facBz  !! Bz is not upwinded
     if (VhallZ .GT. 0.) then
        !! By mag field
        dB_left = (U(MAGY_VAR,ix,iy,iz-1) - U(MAGY_VAR,ix,iy,iz-2))*idz
        dB_right = (U(MAGY_VAR,ix,iy,iz) - U(MAGY_VAR,ix,iy,iz-1))*idz
        dB_lim = minmod(dB_left,dB_right)
        By = U(MAGY_VAR,ix,iy,iz-1) + 0.5*dB_lim/idz
        !! Bx mag field
        dB_left = (U(MAGX_VAR,ix,iy,iz-1) - U(MAGX_VAR,ix,iy,iz-2))*idz
        dB_right = (U(MAGX_VAR,ix,iy,iz) - U(MAGX_VAR,ix,iy,iz-1))*idz
        dB_lim = minmod(dB_left,dB_right)
        Bx = U(MAGX_VAR,ix,iy,iz-1) + 0.5*dB_lim/idz        
     else
        !! Bz mag field
        dB_left = (U(MAGY_VAR,ix,iy,iz) - U(MAGY_VAR,ix,iy,iz-1))*idz
        dB_right = (U(MAGY_VAR,ix,iy,iz+1) - U(MAGY_VAR,ix,iy,iz))*idz
        dB_lim = minmod(dB_left,dB_right)
        By = U(MAGY_VAR,ix,iy,iz) - 0.5*dB_lim/idz
        !! Bx mag field
        dB_left = (U(MAGX_VAR,ix,iy,iz) - U(MAGX_VAR,ix,iy,iz-1))*idz
        dB_right = (U(MAGX_VAR,ix,iy,iz+1) - U(MAGX_VAR,ix,iy,iz))*idz
        dB_lim = minmod(dB_left,dB_right)
        Bx = U(MAGX_VAR,ix,iy,iz) - 0.5*dB_lim/idz        
     endif
#endif

     !! Not upwinding
     Bx = facBx
     By = facBy
     Bz = facBz

     !! E = -vhall x B
     if (hy_useHall_limMode) then
        Ex = -(-VhallZ*By)
        Ey = -(VhallZ*Bx)
     else
        Ex = -(VhallY*Bz - VhallZ*By)
        Ey = -(VhallZ*Bx - VhallX*Bz)
     endif


#ifdef SHOK_VAR 
     if(U(SHOK_VAR,ix,iy,iz) < 0.5 .and. U(SHOK_VAR,ix,iy,iz-1) < 0.5 ) then
#endif 

     Flux(F06MAGX_FLUX) = Flux(F06MAGX_FLUX) - Ey  !!!! x-component of the zflux (Induction equation)
     Flux(F07MAGY_FLUX) = Flux(F07MAGY_FLUX) + Ex  !!!! y-component of the zflux (Induction equation)
     Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + Ex*By - Ey*Bx !!!! z-component of the Poynting vector (Total energy equation)

#ifdef SHOK_VAR   
     endif
#endif  

  end select  !! sweepDir

  !! Release pointer
  call Grid_releaseBlkPtr(blockID,U,CENTER)


  if ((hy_geometry .ne. CYLINDRICAL) .and. (hy_geometry .ne. CARTESIAN)) then
      print *, &
        "[hy_uhd_addHallFluxes]: Hall effect only works for either Cartesian or Cylindrical coordinates!" 
  endif


  End Subroutine hy_uhd_addHallFluxes
