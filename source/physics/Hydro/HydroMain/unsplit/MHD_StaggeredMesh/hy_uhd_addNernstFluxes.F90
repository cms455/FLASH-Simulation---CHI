!!****if* source/physics/Hydro/HydroMain/unsplit/MHD_StaggeredMesh/hy_uhd_addNernstFluxes
!!
!! NAME
!!
!!  hy_uhd_addNernstFluxes
!!
!!
!! SYNOPSIS
!!
!!  call hy_uhd_addNernstFluxes(integer(IN) :: blockID,
!!                            integer(IN) :: blkLimitsGC(LOW:HIGH,MDIM),
!!                            integer(IN) :: ix,
!!                            integer(IN) :: iy,
!!                            integer(IN) :: iz,
!!                            real(IN)    :: Flux,
!!                            integer(IN) :: sweepDir,
!!                            real, optional, intent(IN) :: dt)
!!
!!
!! DESCRIPTION
!!
!!  Adds Nernst fluxes to total MHD fluxes.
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
!! where Ohm's law for Nernst terms gives electric fields by
!! E = -vnernst x B = betacross*boltz*gradTe / (qele*B) x B
!!
!! For the energy update we compute the flux as E x B
!!
!!
!! FURTHER DEVELOPMENT NEEDED
!!
!! The betacross coefficient also appears in the heat flux q as
!! q = -betacross*Te/qele*(b x j) = -betacross*Te/(qele*B)*(B x j),
!! where j is the current density.
!!
!! This is sometimes called the Ettingshausen effect, which can
!! be included as an additional energy flux since
!! dEner/dt + div(q) = 0
!! It should also be included in internal energy flux (total and electron)
!!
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

Subroutine hy_uhd_addNernstFluxes(blockID,blkLimitsGC,ix,iy,iz,Flux,sweepDir,dt)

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
                             hy_useNernst, &
                             hy_useNernst_limMode, &
                             hy_nernstFlMode, &
                             hy_nernstFlCoef
  use Hydro_data, ONLY: hy_geometry, hy_conserveAngField
  use hy_slopeLimiters, ONLY : minmod
  use Thermoelectric_interface, ONLY : Thermoelectric
  use hy_uhd_interface, ONLY : hy_uhd_getFaceCurrents
  use PlasmaState_interface, ONLY : PlasmaState_logLambda, PlasmaState_tau
#ifdef FLASH_MULTISPECIES
  use Multispecies_interface, ONLY: Multispecies_getSumFrac
#else
  use Eos_data, ONLY : eos_singleSpeciesZ
#endif


  implicit none

  !! Argument List ----------------------------------------------------------
  integer, INTENT(IN) :: blockID,ix,iy,iz
  integer, dimension(LOW:HIGH,MDIM),intent(IN) :: blkLimitsGC 
  real, dimension(NFLUXES), intent(INOUT) :: Flux
  integer, INTENT(IN) :: sweepDir
  real, optional, intent(IN) :: dt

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
  real :: nele, tele, tion, nion, tau, omega, chi, zbar, mion
  real :: zfullFrac, zfull, z2fullFrac, z2full, zeff, llee, llei
  integer :: teleVar, tionVar
  real :: Ex, Ey, Ez
  real :: Bx, By, Bz, Bmag, facBx, facBy, facBz
  real :: betacross, betalimited, flFactor, facVnernst
  real :: gradTeX, gradTeY, gradTeZ
  real :: VnernstX, VnernstY, VnernstZ
  real :: abar
  real :: dB_left, dB_right, dB_lim
  real :: jx, jy, jz, qx, qy, qz, qmax, vnernst, vmax
  integer :: sweepDirLoc, ixLoc, iyLoc, izLoc
  integer, dimension(LOW:HIGH,MDIM) :: blkLimitsGCLoc 

  if (.not. hy_useNernst) return

  if (hy_useNernst .and. (hy_geometry == CYLINDRICAL) .and. (.not.hy_conserveAngField)) then
    print *, "[hy_uhd_addNernstFluxes]: Nernst works only with hy_conserveAngField=TRUE. Nernst effect turned off." 
    return
  end if

#ifdef FLASH_UHD_3T

  oneTemp = .false.

  if (oneTemp) then
     teleVar = TEMP_VAR
     tionVar = TEMP_VAR
     
  else
     teleVar = TELE_VAR
     tionVar = TION_VAR
  endif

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
  tele = facU(teleVar)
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

  !! In most references, betacross has a factor of chi in front.
  !! Here, we expand this as omega*tau, include it in facVnernst, and simplify.
  call Thermoelectric(facU,betaCross=betacross)
  facVnernst = -hy_boltz*tau*betacross/hy_mele


  !! Get temperature gradients
  !! In cylindrical, gradTeX is the r-gradient, gradTeY is z-gradient
  select case(sweepDir)
  case(DIR_X)
      gradTeX = 0.0
      gradTeY = 0.0
      gradTeZ = 0.0

      gradTeX = (U(teleVar,ix,iy,iz) - U(teleVar,ix-1,iy,iz))*idx

#if NDIM >= 2
      gradTeY = (U(teleVar,ix,  iy+1,iz) - U(teleVar,ix,  iy-1,iz) &
                +  U(teleVar,ix-1,iy+1,iz) - U(teleVar,ix-1,iy-1,iz))*0.25*idy

#if NDIM == 3
      gradTeZ = (U(teleVar, ix,  iy,iz+1) - U(teleVar, ix,  iy, iz-1)&
                +  U(teleVar, ix-1,iy,iz+1) - U(teleVar, ix-1,iy, iz-1))*0.25*idz
#endif
#endif

  case(DIR_Y)
      gradTeX = 0.0
      gradTeY = 0.0
      gradTeZ = 0.0

      gradTeX = (U(teleVar,ix+1,iy,iz) - U(teleVar,ix-1,iy,iz) &
                +  U(teleVar,ix+1,iy-1,iz) - U(teleVar,ix-1,iy-1,iz))*0.25*idx 

      gradTeY = (U(teleVar,ix,iy,iz) - U(teleVar,ix,iy-1,iz))*idy       

#if NDIM == 3
      gradTeZ = (U(teleVar,ix,iy,iz+1) - U(teleVar,ix,iy,iz-1) &
                +  U(teleVar,ix,iy-1,iz+1) - U(teleVar,ix,iy-1,iz-1))*0.25*idz
#endif

  case(DIR_Z)
      gradTeX = 0.0
      gradTeY = 0.0
      gradTeZ = 0.0

      gradTeX = (U(teleVar,ix+1  ,iy,iz) - U(teleVar,ix-1  ,iy,iz) &
                    + U(teleVar,ix+1,iy,iz-1) - U(teleVar,ix-1,iy,iz-1))*0.25*idx

      gradTeY = (U(teleVar,ix  ,iy+1,iz) - U(teleVar,ix  ,iy-1,iz) &
                    + U(teleVar,ix,iy+1,iz-1) - U(teleVar,ix,iy-1,iz-1))*0.25*idy

      gradTeZ = (U(teleVar,ix,iy,iz) - U(teleVar,ix,iy,iz-1))*idz

  end select


  !! Calculate vnernst
  VnernstX = facVnernst*gradTeX 
  VnernstY = facVnernst*gradTeY
  VnernstZ = facVnernst*gradTeZ


  !! Limiting Nernst velocity for stability
  vmax = hy_nernstFlCoef*sqrt(hy_boltz*tele/hy_mele)/2.5
  vnernst = sqrt(VnernstX**2+VnernstY**2+VnernstZ**2) 
  select case(hy_nernstFlMode)
  case(FL_NONE)
     betalimited = betacross
  case(FL_HARMONIC)
     betalimited = 1.0 / (1.0/betacross + abs(vnernst/betacross)/vmax)
  case(FL_MINMAX)
     betalimited = min(betacross, vmax/abs(vnernst/betacross))
  case(FL_LARSEN)
     betalimited = 1.0 / sqrt((1.0/betacross)**2 + (abs(vnernst/betacross)/vmax)**2)
  case DEFAULT
     call Driver_abortFlash("[hy_uhd_addNernstFluxes] Invalid Flux limiter type")
  end select
  flFactor = betalimited/betacross
  VnernstX = VnernstX * flFactor
  VnernstY = VnernstY * flFactor
  VnernstZ = VnernstZ * flFactor

  !! Reset betacross so that Ettingshausen heat flux is consistent
  betacross = betalimited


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


  !! Calculate fluxes (somewhat independent of geometry)
  select case(sweepDir)
  case(DIR_X) !!! Here we need Ey and Ez
    Ex = 0.0
    Ey = 0.0
    Ez = 0.0
    qx = 0.0
    qy = 0.0
    qz = 0.0

#if (0)
    !!! Upwinding transverse transport of magnetic field (limited piecewise linear recon)...
    Bx = facBx  !! Bx is not upwinded
    if (VnernstX .GT. 0.) then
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
    end if
#endif

    !! Not upwinding
    Bx = facBx
    By = facBy
    Bz = facBz

    !! In cylindrical, -vnernst x B is different, just like the other cross products
    !! E = -vnernst x B
    if (hy_useNernst_limMode) then
      if (hy_geometry == CARTESIAN) then
        Ey = -(-VnernstX*Bz)
        Ez = -(VnernstX*By)
      elseif (hy_geometry == CYLINDRICAL) then
        Ey = -(VnernstX*Bz)
        Ez = -(-VnernstX*By)
      end if
    else
      if (hy_geometry == CARTESIAN) then
        Ey = -(VnernstZ*Bx - VnernstX*Bz)
        Ez = -(VnernstX*By - VnernstY*Bx)
      elseif (hy_geometry == CYLINDRICAL) then
        Ey = -(VnernstX*Bz - VnernstZ*Bx)
        Ez = -(VnernstY*Bx - Vnernstx*BY)
      end if
    end if


    !! q = -betacross*Te/(qele*B)*(B x j)
    !! Use face B-fields (not upwinded)
    !! Recall, betacross does not have its usual factor of chi
    !! in front so we again expand it as omega*tau and simplify.
    if (hy_geometry == CARTESIAN) then
      qx = -betacross*tau*hy_boltz*tele/hy_mele*(facBy*jz - facBz*jy)
    elseif (hy_geometry == CYLINDRICAL) then
      qx = -betacross*tau*hy_boltz*tele/hy_mele*(facBz*jy - facBy*jz)
    end if


#if(0)
    !! Limit the heat flux, adjust beta coefficient accordingly
    qmax = hy_nernstFlCoef*sqrt(hy_boltz*tele/hy_mele)*nele*hy_boltz*tele
    select case(hy_nernstFlMode)
    case(FL_NONE)
       betalimited = betacross
    case(FL_HARMONIC)
       betalimited = 1.0 / (1.0/betacross + abs(qx/betacross)/qmax)
    case(FL_MINMAX)
       betalimited = min(betacross, qmax/abs(qx/betacross))
    case(FL_LARSEN)
       betalimited = 1.0 / sqrt((1.0/betacross)**2 + (abs(qx/betacross)/qmax)**2)
    case DEFAULT
       call Driver_abortFlash("[hy_uhd_addNernstFluxes] Invalid Flux limiter type")
    end select
    flFactor = betalimited/betacross
    qx = qx*flFactor

    !! Adjust E-fields by same factor for consistency
    Ey = Ey*flFactor
    Ez = Ez*flFactor
#endif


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
         Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) - Ey  !!!! z-component of the xflux (Induction equation)
                                                       !!!! this is still NOT added as a source if not conserveAngField (TODO?)
      end if
      Flux(F07MAGY_FLUX) = Flux(F07MAGY_FLUX) + Ez  !!!! y-component of the xflux (Induction equation)
      Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + Ez*By - Ey*Bz !!!! x-component of the Poynting vector (Total energy equation)
    end if
    Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + qx  !!!! x-component of the heat flux
    Flux(F10EINT_FLUX) = Flux(F10EINT_FLUX) + qx  !!!! total internal energy flux
    Flux(F12EI1A_FLUX) = Flux(F12EI1A_FLUX) + qx  !!!! electron internal energy flux

#ifdef SHOK_VAR   
    end if
#endif   

  case(DIR_Y) !!! Here we need Ex and Ez
    Ex = 0.0
    Ey = 0.0
    Ez = 0.0
    qx = 0.0
    qy = 0.0
    qz = 0.0

#if (0)
    !!! Upwinding transverse transport of magnetic field (limited piecewise linear recon)...
    By = facBy  !! By is not upwinded
    if (VnernstY .GT. 0.) then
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
    end if
#endif

     !! Not upwinding
     Bx = facBx
     By = facBy
     Bz = facBz

    !! In cylindrical, -vnernst x B is different, just like the other cross products
    !! E = -vnernst x B
    if (hy_useNernst_limMode) then
      if (hy_geometry == CARTESIAN) then 
        Ex = -(VnernstY*Bz)
        Ez = -(-VnernstY*Bx)
      elseif (hy_geometry == CYLINDRICAL) then
        Ex = -(-VnernstY*Bz)
        Ez = -(VnernstY*Bx)
      end if
    else
      if (hy_geometry == CARTESIAN) then 
        Ex = -(VnernstY*Bz - VnernstZ*By)
        Ez = -(VnernstX*By - VnernstY*Bx)
      elseif (hy_geometry == CYLINDRICAL) then
        Ex = -(VnernstZ*By - VnernstY*Bz)
        Ez = -(VnernstY*Bx - VnernstX*By)
      end if
    end if


    !! q = -betacross*Te/(qele*B)*(B x j)
    !! Use face B-fields (not upwinded)
    !! Recall, betacross does not have its usual factor of chi
    !! in front so we again expand it as omega*tau and simplify.
    if (hy_geometry == CARTESIAN) then 
      qy = -betacross*tau*hy_boltz*tele/hy_mele*(Bz*jx - Bx*jz)
    elseif (hy_geometry == CYLINDRICAL) then
      qy = -betacross*tau*hy_boltz*tele/hy_mele*(Bx*jz - Bz*jx)
    end if

#ifdef SHOK_VAR 
    if(U(SHOK_VAR,ix,iy,iz) < 0.5 .and. U(SHOK_VAR,ix,iy-1,iz) < 0.5 ) then
#endif   

    if (hy_geometry == CARTESIAN) then 
      Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) - Ex  !!!! z-component of the yflux (Induction equation)
      Flux(F06MAGX_FLUX) = Flux(F06MAGX_FLUX) + Ez  !!!! x-component of the yflux (Induction equation)
      Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + Ez*Bx - Ex*Bz !!!! y-component of the Poynting vector (Total energy equation)
    elseif (hy_geometry == CYLINDRICAL) then
      Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) + Ex  !!!! z-component of the yflux (Induction equation)
      Flux(F06MAGX_FLUX) = Flux(F06MAGX_FLUX) - Ez  !!!! x-component of the yflux (Induction equation)
      Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + Ex*Bz - Ez*Bx !!!! y-component of the Poynting vector (Total energy equation)
    end if
    Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + qy  !!!! y-component of the heat flux
    Flux(F10EINT_FLUX) = Flux(F10EINT_FLUX) + qy  !!!! total internal energy flux
    Flux(F12EI1A_FLUX) = Flux(F12EI1A_FLUX) + qy  !!!! electron internal energy flux


#ifdef SHOK_VAR   
    end if
#endif   

  case(DIR_Z) !!! Here we need Ex and And Ey
    Ex = 0.0
    Ey = 0.0
    Ez = 0.0
    qx = 0.0
    qy = 0.0
    qz = 0.0

#if (0)
    !!! Upwinding transverse transport of magnetic field (limited piecewise linear recon)...
    Bz = facBz  !! Bz is not upwinded
    if (VnernstZ .GT. 0.) then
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
    end if
#endif

     !! Not upwinding
     Bx = facBx
     By = facBy
     Bz = facBz

    !! E = -vnernst x B
    if (hy_useNernst_limMode) then
      Ex = -(-VnernstZ*By)
      Ey = -(VnernstZ*Bx)
    else
      Ex = -(VnernstY*Bz - VnernstZ*By)
      Ey = -(VnernstZ*Bx - VnernstX*Bz)
    end if


    !! q = -betacross*Te/(qele*B)*(B x j)
    !! Use face B-fields (not upwinded)
    !! Recall, betacross does not have its usual factor of chi
    !! in front so we again expand it as omega*tau and simplify.
    qz = -betacross*tau*hy_boltz*tele/hy_mele*(facBx*jy - facBy*jx)


#ifdef SHOK_VAR 
    if(U(SHOK_VAR,ix,iy,iz) < 0.5 .and. U(SHOK_VAR,ix,iy,iz-1) < 0.5 ) then
#endif 

    Flux(F06MAGX_FLUX) = Flux(F06MAGX_FLUX) - Ey  !!!! x-component of the zflux (Induction equation)
    Flux(F07MAGY_FLUX) = Flux(F07MAGY_FLUX) + Ex  !!!! y-component of the zflux (Induction equation)
    Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + Ex*By - Ey*Bx !!!! z-component of the Poynting vector (Total energy equation)
    Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + qz  !!!! z-component of the heat flux
    Flux(F10EINT_FLUX) = Flux(F10EINT_FLUX) + qz  !!!! total internal energy flux
    Flux(F12EI1A_FLUX) = Flux(F12EI1A_FLUX) + qz  !!!! electron internal energy flux

#ifdef SHOK_VAR   
    end if
#endif  

  end select  !! end select sweepDir

  !! Release pointer
  call Grid_releaseBlkPtr(blockID,U,CENTER)

#endif  !! end of #ifdef FLASH_UHD_3T

  if ((hy_geometry .ne. CYLINDRICAL) .and. (hy_geometry .ne. CARTESIAN)) then
      print *, &
        "[hy_uhd_addNernstFluxes]: Nernst effect only works for either Cartesian or Cylindrical coordinates!" 
  endif

end subroutine hy_uhd_addNernstFluxes
