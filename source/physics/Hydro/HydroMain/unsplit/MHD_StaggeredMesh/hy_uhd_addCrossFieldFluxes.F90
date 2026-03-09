!!****if* source/physics/Hydro/HydroMain/unsplit/MHD_StaggeredMesh/hy_uhd_addCrossFieldFluxes
!!
!! NAME
!!
!!  hy_uhd_addCrossFieldFluxes
!!
!!
!! SYNOPSIS
!!
!!  call hy_uhd_addCrossFieldFluxes(integer(IN) :: blockID,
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
!!  Adds thermoelectric cross-field fluxes to total MHD fluxes.
!!  Cross-field refers to the (betapar-betaperp) term
!!  that appears in the heat flux and in Ohm's law.
!!  We are calling the betapar term Seebeck (for both Ohm's
!!  Law and the heat flux equation).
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
!! where Ohm's law for cross-field terms gives electric fields by
!! E = -betapar*boltz*gradTe/qele - (vcross x B)
!! vcross = -(betapar-betaperp)*boltz / (qele*B**2) * (B x gradTe)
!! 
!! For the energy update we compute the flux as E x B
!!
!!
!! The betapar and betaperp coefficient also appear in the heat flux q as
!! q = -betapar*Te/qele*j - (betapar-betaperp)*Te/(qele*B**2) * B x (B x j)
!! where j is the current density.
!!
!! This can be included as an additional energy flux since
!! dEner/dt + div(q) = 0
!! It should also be included in internal energy flux (total and electron)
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

Subroutine hy_uhd_addCrossFieldFluxes(blockID,blkLimitsGC,ix,iy,iz,Flux,sweepDir,dt)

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
                             hy_useCrossField, &
                             hy_useCrossField_limMode, &
                             hy_crossfieldFlMode, &
                             hy_crossfieldFlCoef, &
                             hy_useSeebeck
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
  real :: nele, tele, nion, tion, tau, omega, chi, zbar
  real    :: mion, zfullFrac, z2fullFrac, zfull, z2full, zeff, llee, llei
  integer :: teleVar, tionVar
  real :: Ex, Ey, Ez
  real :: Bx, By, Bz, Bmag, facBx, facBy, facBz
  real :: betapar, betaperp, betanew, facVcross
  real :: gradTeX, gradTeY, gradTeZ
  real :: VcrossX, VcrossY, VcrossZ, vMag
  real :: abar
  real :: dB_left, dB_right, dB_lim
  real :: jx, jy, jz, qx, qy, qz
  real :: BcrossjX, BcrossjY, BcrossjZ
  integer :: sweepDirLoc, ixLoc, iyLoc, izLoc
  integer, dimension(LOW:HIGH,MDIM) :: blkLimitsGCLoc 

  if (.not. (hy_useCrossField .or. hy_useSeebeck)) return

  if (hy_useCrossField .and. (hy_geometry == CYLINDRICAL) .and. (.not.hy_conserveAngField)) then
    print *, "[hy_uhd_addCrossFieldFluxes]: &
      & Thermoelectric cross-field works only with hy_conserveAngField=TRUE. Cross-Field effect turned off." 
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
  call PlasmaState_logLambda(ELE_ELE, tele, tele, nele, mion, zbar, llee)
  call PlasmaState_logLambda(ELE_ION, tele, tion, nele, mion, zbar, llei)

  !! "effective" Z as defined by DaviesWen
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
  zeff = (z2full*llei) / (zfull*llee)

  facBx = facU(MAGX_VAR)
  facBy = facU(MAGY_VAR)
  facBz = facU(MAGZ_VAR)
  Bmag = sqrt(dot_product(facU(MAGX_VAR:MAGZ_VAR),facU(MAGX_VAR:MAGZ_VAR)))

  call PlasmaState_tau(ELE_ION, tele, llei, zbar, nion, tau)
  omega = hy_qele*Bmag/hy_mele
  chi = omega*tau

  call Thermoelectric(facU,betapar,betaperp,betaNew=betanew)

  !! Do not use betanew if zeff < 1
  !! betanew effectively replaces (betapar-betaperp)/chi
  if (Bmag == 0.0) then
     facVcross = 0.0
  else
     if (zeff < 1.) then
        facVcross = -(betapar-betaperp)*hy_boltz*tau/(chi*Bmag*hy_mele)
     else
        facVcross = -(betanew)*hy_boltz*tau/(Bmag*hy_mele)
     endif
  endif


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

  !! Calculate vcross
  !! vcross ~ B x gradTe
  if (hy_geometry == CARTESIAN) then
    VcrossX = facVcross*(facBy*gradTeZ - facBz*gradTeY)
    VcrossY = facVcross*(facBz*gradTeX - facBx*gradTeZ)
    VcrossZ = facVcross*(facBx*gradTeY - facBy*gradTeX)
  elseif (hy_geometry == CYLINDRICAL) then
    VcrossX = facVcross*(facBz*gradTeY - facBy*gradTeZ)
    VcrossY = facVcross*(facBx*gradTeZ - facBz*gradTeX)
    VcrossZ = facVcross*(facBy*gradTeX - facBx*gradTeY)
  end if

  !! Limiting cross-field velocity for stability
  vMag = sqrt(VcrossX**2+VcrossY**2+VcrossZ**2) / & 
      (hy_crossfieldFlCoef*sqrt(hy_boltz*tele/hy_mele))
  select case(hy_crossfieldFlMode)
    case(FL_NONE)
       vMag = 1.0
    case(FL_HARMONIC)
       vMag = 1.0 / (1.0 + vMag)
    case(FL_MINMAX)
       vMag = 1.0 / max(1.0, vMag)
    case(FL_LARSEN)
       vMag = 1.0 / sqrt(1.0 + vMag**2)
    case DEFAULT
       call Driver_abortFlash("[hy_addCrossFieldFluxes] Invalid Flux limiter type")
  end select
  VcrossX = VcrossX * vMag
  VcrossY = VcrossY * vMag
  VcrossZ = VcrossZ * vMag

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
     Bx = facBx !! Bx is not upwinded
     if (VcrossX > 0.) then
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
     elseif (VcrossX < 0.) then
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
     end if
#endif

     !! Not upwinding
     Bx = facBx
     By = facBy
     Bz = facBz

     !! E = -vcross x B
     if (hy_useCrossField) then
        if (hy_useCrossField_limMode) then
           if (hy_geometry == CARTESIAN) then
              Ey = -(-VcrossX*Bz)
              Ez = -(VcrossX*By)
           elseif (hy_geometry == CYLINDRICAL) then
              Ey = -(VcrossX*Bz)
              Ez = -(-VcrossX*By)
           end if
        else
           if (hy_geometry == CARTESIAN) then
              Ey = -(VcrossZ*Bx - VcrossX*Bz)
              Ez = -(VcrossX*By - VcrossY*Bx)
           elseif (hy_geometry == CYLINDRICAL) then
              Ey = -(VcrossX*Bz - VcrossZ*Bx)
              Ez = -(VcrossY*Bx - VcrossX*By)
           end if
        end if
     end if

     !! Add betapar term
     if (hy_useSeebeck) then
        Ey = Ey - betapar*hy_boltz/hy_qele*gradTeY 
        Ez = Ez - betapar*hy_boltz/hy_qele*gradTeZ 
     end if


     !! q = -betapar*Te/qele*j - (betapar-betaperp)*Te*tau/(chi*mele*c*B) * B x (B x j)
     !! Do not use betanew if zeff < 1
     if (hy_useCrossField) then
        !! Since q contains two cross products, we don't have to switch signs for CYLINDRICAL
        !! qx ~ (By*BcrossjZ - Bz*BcrossjY)
        !! Use face B-fields (not upwinded)
        BcrossjY = facBz*jx - facBx*jz
        BcrossjZ = facBx*jy - facBy*jx
        qx = facVcross*tele*(facBy*BcrossjZ - facBz*BcrossjY)
     end if

     if (hy_useSeebeck) qx = qx - betapar*hy_boltz*tele/hy_qele*jx


#ifdef SHOK_VAR   
     if(U(SHOK_VAR,ix,iy,iz) < 0.5 .and. U(SHOK_VAR,ix-1,iy,iz) < 0.5 ) then
#endif   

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
     if (VcrossY > 0.) then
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
     elseif (VcrossY < 0.) then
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
     end if
#endif

     !! Not upwinding
     Bx = facBx
     By = facBy
     Bz = facBz

     !! E = -vcross x B
     if (hy_useCrossField) then
        if (hy_useCrossField_limMode) then
           if (hy_geometry == CARTESIAN) then
              Ex = -(VcrossY*Bz)
              Ez = -(-VcrossY*Bx)
           elseif (hy_geometry == CYLINDRICAL) then
              Ex = -(-VcrossY*Bz)
              Ez = -(VcrossY*Bx)
           end if
        else
           if (hy_geometry == CARTESIAN) then
              Ex = -(VcrossY*Bz - VcrossZ*By)
              Ez = -(VcrossX*By - VcrossY*Bx)
           elseif (hy_geometry == CYLINDRICAL) then
              Ex = -(VcrossZ*By - VcrossY*Bz)
              Ez = -(VcrossY*Bx - VcrossX*By)
           end if
        end if
     end if

     !! Add betapar term
     if (hy_useSeebeck) then
        Ex = Ex - betapar*hy_boltz/hy_qele*gradTeX 
        Ez = Ez - betapar*hy_boltz/hy_qele*gradTeZ 
     end if


     !! q = -betapar*Te/qele*j - (betapar-betaperp)*Te*tau/(chi*mele*c*B) * B x (B x j)
     !! Do not use betanew if zeff < 1
     !! betanew effectively replaces (betapar-betaperp)/chi
     if (hy_useCrossField) then
        !! Since q contains two cross products, we don't have to switch signs for CYLINDRICAL
        !! qy ~ (Bz*BcrossjX - Bx*BcrossjZ)
        !! Use face B-fields (not upwinded)
        BcrossjX = facBy*jz - facBz*jy
        BcrossjZ = facBx*jy - facBy*jx
        qy = facVcross*tele*(facBz*BcrossjX - facBx*BcrossjZ)
     end if

     if (hy_useSeebeck) qy = qy - betapar*hy_boltz*tele/hy_qele*jy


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
     endif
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
     if (VcrossZ > 0.) then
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
     elseif (VcrossZ < 0.) then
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
     end if
#endif

     !! Not upwinding
     Bx = facBx
     By = facBy
     Bz = facBz

     !! E = -vcross x B
     if (hy_useCrossField) then
        if (hy_useCrossField_limMode) then
           Ex = -(-VcrossZ*By)
           Ey = -(VcrossZ*Bx)
        else
           Ex = -(VcrossY*Bz - VcrossZ*By)
           Ey = -(VcrossZ*Bx - VcrossX*Bz)
        end if
     end if

     !! Add betapar term
     if (hy_useSeebeck) then
        Ex = Ex - betapar*hy_boltz/hy_qele*gradTeX 
        Ey = Ey - betapar*hy_boltz/hy_qele*gradTeY 
     end if


     !! q = -betapar*Te/qele*j - (betapar-betaperp)*Te*tau/(chi*mele*c*B) * B x (B x j)
     !! Do not use betanew if zeff < 1
     !! betanew effectively replaces (betapar-betaperp)/chi
     if (hy_useCrossField) then
        !! qz ~ (Bx*BcrossjY - By*BcrossjX)
        !! Use face B-fields (not upwinded)
        BcrossjX = facBy*jz - facBz*jy
        BcrossjY = facBz*jx - facBx*jz
        qz = facVcross*tele*(facBx*BcrossjY - facBy*BcrossjX)
     endif

     if (hy_useSeebeck) qz = qz - betapar*hy_boltz*tele/hy_qele*jz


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
        "[hy_uhd_addCrossFieldFluxes]:&
        &Thermoelectric cross-field effect only works for either Cartesian or Cylindrical coordinates!" 
  endif

end subroutine hy_uhd_addCrossFieldFluxes

