!!****if* source/physics/Hydro/HydroMain/unsplit/MHD_StaggeredMesh/hy_uhd_addResistiveFluxes
!!
!! NAME
!!
!!  hy_uhd_addResistiveFluxes
!!
!!
!! SYNOPSIS
!!
!!  call hy_uhd_addResistiveFluxes(integer(IN) :: blockID,
!!                            integer(IN) :: blkLimitsGC(LOW:HIGH,MDIM),
!!                            integer(IN) :: ix,
!!                            integer(IN) :: iy,
!!                            integer(IN) :: iz,
!!                            real(IN)    :: Flux,
!!                            integer(IN) :: sweepDir)
!!
!!
!! DESCRIPTION
!!
!!  Adds Resistivec fluxes to total MHD fluxes.
!!
!!  We are solving induction equations
!! dB/dt + curlE = 0
!!
!!  d  / Bx \    d /  0  \    d /  Ez \     d / -Ey \
!! ----| By | + ---| -Ez | + ---|  0  |  + ---|  Ex | = 0, 
!!  dt \ Bz /   dx \  Ey /   dy \ -Ex /    dz \  0  /
!!
!! dEner/dt + div( E x B ) (mind the sign!)
!!
!! where Ohm's law for Resistive terms gives electric fields by
!! E = etapar*j - (vresist x B) 
!! vresist = (etapar-etaperp)/B^2 * (B x j) - etacross/B * j
!!
!! In this form, etapar appears as a diffusive term, and there is an
!! advective term with v ~ (etapar - etaperp).
!!
!! (etacross has been moved to hy_uhd_addHallFluxes)
!! 
!! For the energy update we compute the flux as E x B
!!
!!
!! SPECIAL NOTE
!! 
!!  For cylindrical geometry, the signs can get confusing.
!!  Every time there is a cross product, an additional minus sign is introduced
!!  because FLASH coordinates are off by one permutation of physical coordinates.
!!  Physically, the coordinates are (r, phi, z), but in FLASH we have (r, z, phi).
!!  To make things more confusing, we call (r, z, phi) --> (x, y, z).
!!
!!  So in CARTESIAN, you have the usual cross product:
!!  A x B = (Ay*Bz - Az*By) xhat
!!          (Az*Bx - Ax*Bz) yhat
!!          (Ax*By - Ay*Bx) zhat
!!
!!  And in CYLINDRICAL: 
!!  A x B = (Aphi*Bz - Az*Bphi) rhat        (Az*By - Ay*Bz) xhat
!!          (Ar*Bphi - Aphi*Br) zhat   ==>  (Ax*Bz - Az*Bx) yhat
!!          (Az*Br   - Ar*Bz) phihat        (Ay*Bx - Ax*By) zhat
!!
!!  Notice how the result in FLASH coordinates for cylindrical is 
!!  exactly - the result from Cartesian geometry.
!!
!!  In this subroutine, this affects these calculations:
!!  j = curlB
!!  vresist ~ B x j
!!  E = -vresist x B
!!  magnetic flux: curlE (this curl is not literally calulated here, but we need to add
!!                        the flux in the correct direciton with the correct sign)
!!  Poynting (energy) flux: E x B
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

Subroutine hy_uhd_addResistiveFluxes(blockID,blkLimitsGC,ix,iy,iz,Flux,sweepDir)

  use Grid_interface, ONLY : Grid_getBlkPtr,     &
                             Grid_releaseBlkPtr, &
                             Grid_getDeltas,     &
                             Grid_getCellCoords
  use Eos_interface,  ONLY : Eos_wrapped,        &
                             Eos_getAbarZbar
  use Hydro_data,     ONLY : hy_avogadro,        &
                             hy_qele,            &
                             hy_geometry,        &
                             hy_boltz, &
                             hy_hbar, &
                             hy_mele, &
                             hy_useAuxEintEqn, &
                             hy_cfl, &
                             hy_useMagneticResistivity, &
                             hy_resistivitySolver, hy_resistivityForm, &
                             hy_useResistive_limMode
  use Hydro_data, ONLY: hy_geometry, hy_conserveAngField, hy_onlySHZRes
  use hy_slopeLimiters, ONLY : minmod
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
  real, dimension(NFLUXES), intent(INOUT) :: Flux
  integer, INTENT(IN) :: sweepDir

  !!! Internal variables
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
  real :: nele, tele, nion, mion, llee, llei, tau, omega, chi, zbar
  real :: zfullFrac, zfull, z2fullFrac, z2full, zeff
  integer :: tempVar
  real :: Ex, Ey, Ez
  real :: Bx, By, Bz, Bmag, facBx, facBy, facBz
  real :: etapar, etaperp, facVresist
  real :: VresistX, VresistY, VresistZ
  real :: abar
  real :: dB_left, dB_right, dB_lim
  real :: jx, jy, jz
  integer :: sweepDirLoc, ixLoc, iyLoc, izLoc
  integer, dimension(LOW:HIGH,MDIM) :: blkLimitsGCLoc 

  if (.not. hy_useMagneticResistivity) return

  !! Don't add any resistive fluxes if we're already doing implicit magnetic diffusion
  if (hy_resistivitySolver == IMPLCT) return

#ifdef FLASH_UHD_3T
  tempVar = TELE_VAR
#else
  tempVar = TEMP_VAR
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
  zbar = ye/sumY
  abar = 1.0/sumY
  nion = nele/zbar
  mion = abar / hy_avogadro
  call PlasmaState_logLambda(ELE_ELE, tele, tele, nele, mion, zbar, llee, hy_onlySHZRes)
  call PlasmaState_logLambda(ELE_ION, tele, tele, nele, mion, zbar, llei, hy_onlySHZRes)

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

  !! Store cell-centered resistivities
  call MagneticResistivity(U(:,ix,iy,iz), etapar, etaperp)
#ifdef RES1_VAR
   U(RES1_VAR,ix,iy,iz) = etapar
#endif
#ifdef RES2_VAR
   U(RES2_VAR,ix,iy,iz) = etaperp
#endif

  !! Get face-centered resistivities
  if (hy_resistivityForm == PARALLEL) then
     call MagneticResistivity(facU, etapar)
     etaperp = etapar
  else
     call MagneticResistivity(facU, etapar, etaperp)
     if (hy_resistivityForm == PERPENDICULAR) then
        etapar = etaperp
     endif
  endif

  !! vresist = (etapar-etaperp)/B^2 * (B x j)
  if (hy_resistivityForm == FULLANISO) then
     if (Bmag == 0.0) then
        facVresist = 0.
     else
        facVresist = (etapar-etaperp)*hy_qele*tau/(chi*Bmag*hy_mele)
     endif
  else
     facVresist = 0.
  endif


  !! Calculate current j (geometry-dependent)
  sweepDirLoc = sweepDir
  ixLoc = ix
  iyLoc = iy
  izLoc = iz
  blkLimitsGCLoc = blkLimitsGC
  if (hy_geometry == CARTESIAN) then
     call hy_uhd_getFaceCurrents(U,blkLimitsGCLoc,ixLoc,iyLoc,izLoc,sweepDirLoc,idx,idy,idz,jx,jy,jz)
  elseif (hy_geometry == CYLINDRICAL) then
     call hy_uhd_getFaceCurrents(U,blkLimitsGCLoc,ixLoc,iyLoc,izLoc,sweepDirLoc,idx,idy,idz,jx,jy,jz,xCenter)
  endif


  !! Calculate vresist
  !! In cylindrical, B x j is differnt
  !! vresist ~ B x j = (Bz*jy - By*jz) xhat
  !!                   (Bx*jz - Bz*jx) yhat
  !!                   (By*jx - Bx*jy) zhat
  !! vresist = (etapar-etaperp)/B^2 * (B x j)
  if (hy_geometry == CARTESIAN) then
     VresistX = facVresist*(facBy*jz - facBz*jy)
     VresistY = facVresist*(facBz*jx - facBx*jz)
     VresistZ = facVresist*(facBx*jy - facBy*jx)
  elseif (hy_geometry == CYLINDRICAL) then
     VresistX = facVresist*(facBz*jy - facBy*jz)
     VresistY = facVresist*(facBx*jz - facBz*jx)
     VresistZ = facVresist*(facBy*jx - facBx*jy)
  endif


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
     if (VresistX > 0.) then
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
     elseif (VresistX < 0.) then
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
     else
        Bz = facBz
        By = facBy
     endif
#endif

     !! Not upwinding
     Bx = facBx
     By = facBy
     Bz = facBz


     !! In cylindrical, -vresist x B is different, just like the other cross products
     !! E = -vresist x B
     if (hy_useResistive_limMode) then
        if (hy_geometry == CARTESIAN) then
           Ey = -(-VresistX*Bz)
           Ez = -(VresistX*By)
        elseif (hy_geometry == CYLINDRICAL) then
           Ey = -(VresistX*Bz)
           Ez = -(-VresistX*By)
        endif
     else
        if (hy_geometry == CARTESIAN) then
           Ey = -(VresistZ*Bx - VresistX*Bz)
           Ez = -(VresistX*By - VresistY*Bx)
        elseif (hy_geometry == CYLINDRICAL) then
           Ey = -(VresistX*Bz - VresistZ*Bx)
           Ez = -(VresistY*Bx - VresistX*By)
        endif
     endif

     !! Add etapar*j term (etapar is literally etapar in PARALLEL and
     !! FULLANISO cases, but it is actually etaperp in PERPEDICULAR case)
     !! Don't add if this term is handled implicitly (RES_HYBRID)
     if (hy_resistivitySolver /= RES_HYBRID) then
        Ey = Ey + etapar*jy
        Ez = Ez + etapar*jz
     endif


     !! Remember, fluxes have an additional minus sign in cylindrical geometry
     !! because the curlE switches the signs of the cross products
     if (hy_geometry == CARTESIAN) then
        Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) + Ey  !!!! z-component of the xflux (Induction equation)
        Flux(F07MAGY_FLUX) = Flux(F07MAGY_FLUX) - Ez  !!!! y-component of the xflux (Induction equation)
        Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + Ey*Bz - Ez*By !!!! x-component of the Poynting vector (Total energy equation)
     elseif (hy_geometry == CYLINDRICAL) then
        if (hy_conserveAngField) then
           Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) - Ey  !!!! z-component of the xflux (Induction equation)
        endif
        Flux(F07MAGY_FLUX) = Flux(F07MAGY_FLUX) + Ez  !!!! y-component of the xflux (Induction equation)
        Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) - Ey*Bz + Ez*By !!!! x-component of the Poynting vector (Total energy equation)
     endif


  case(DIR_Y) !!! Here we need Ex and Ez
     Ex = 0.0
     Ey = 0.0
     Ez = 0.0

#if (0)
     !!! Upwinding transverse transport of magnetic field (limited piecewise linear recon)...
     By = facBy  !! By is not upwinded
     if (VresistY > 0.) then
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
     elseif (VresistY < 0.) then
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
     else
        Bz = facBz
        Bx = facBx
     endif
#endif

     !! Not upwinding
     Bx = facBx
     By = facBy
     Bz = facBz

     !! In cylindrical, -vresist x B is different, just like the other cross products
     !! E = -vresist x B
     if (hy_useResistive_limMode) then
        if (hy_geometry == CARTESIAN) then
           Ex = -(VresistY*Bz)
           Ez = -(-VresistY*Bx)
        elseif (hy_geometry == CYLINDRICAL) then
           Ex = -(-VresistY*Bz)
           Ez = -(VresistY*Bx)
        endif
     else
        if (hy_geometry == CARTESIAN) then
           Ex = -(VresistY*Bz - VresistZ*By)
           Ez = -(VresistX*By - VresistY*Bx)
        elseif (hy_geometry == CYLINDRICAL) then
           Ex = -(VresistZ*By - VresistY*Bz)
           Ez = -(VresistY*Bx - VresistX*By)
        endif
     endif

     !! Add etapar*j term (etapar is literally etapar in PARALLEL and
     !! FULLANISO cases, but it is actually etaperp in PERPEDICULAR case)
     !! Don't add if this term is handled implicitly (RES_HYBRID)
     if (hy_resistivitySolver /= RES_HYBRID) then
        Ex = Ex + etapar*jx
        Ez = Ez + etapar*jz
     endif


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


  case(DIR_Z) !!! Here we need Ex and Ey
     Ex = 0.0
     Ey = 0.0
     Ez = 0.0

#if (0)
     !!! Upwinding transverse transport of magnetic field (limited piecewise linear recon)...
     Bz = facBz  !! Bz is not upwinded
     if (VresistZ > 0.) then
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
     elseif (VresistZ < 0.) then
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
     else
        By = facBy
        Bx = facBx
     endif
#endif

     !! Not upwinding
     Bx = facBx
     By = facBy
     Bz = facBz

     !! E = -vresist x B
     if (hy_useResistive_limMode) then
        Ex = -(-VresistZ*By)
        Ey = -(VresistZ*Bx)
     else
        Ex = -(VresistY*Bz - VresistZ*By)
        Ey = -(VresistZ*Bx - VresistX*Bz)
     endif

     !! Add etapar*j term (etapar is literally etapar in PARALLEL and
     !! FULLANISO cases, but it is actually etaperp in PERPEDICULAR case)
     !! Don't add if this term is handled implicitly (RES_HYBRID)
     if (hy_resistivitySolver /= RES_HYBRID) then
        Ex = Ex + etapar*jx
        Ey = Ey + etapar*jy
     endif


     Flux(F06MAGX_FLUX) = Flux(F06MAGX_FLUX) - Ey  !!!! x-component of the zflux (Induction equation)
     Flux(F07MAGY_FLUX) = Flux(F07MAGY_FLUX) + Ex  !!!! y-component of the zflux (Induction equation)
     Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + Ex*By - Ey*Bx !!!! z-component of the Poynting vector (Total energy equation)


  end select  !! sweepDir

  !! Release pointer
  call Grid_releaseBlkPtr(blockID,U,CENTER)


end subroutine hy_uhd_addResistiveFluxes
