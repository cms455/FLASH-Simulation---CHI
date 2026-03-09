!!****if* source/physics/Hydro/HydroMain/unsplit_rad/MHD_StaggeredMesh/hy_uhd_addBiermannFluxes
!!
!! NAME
!!
!!  hy_uhd_addBiermannFluxes
!!
!!
!! SYNOPSIS
!!
!!  call hy_uhd_addBiermannFluxes(integer(IN) :: blockID,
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
!!  Adds Biermann battery terms to total MHD fluxes.
!!
!!  We are solving induction equations
!!
!!  d  / Bx \    d /  0  \    d /  Ez \     d / -Ey \
!! ----| By | + ---| -Ez | + ---|  0  |  + ---|  Ex | = 0, 
!!  dt \ Bz /   dx \  Ey /   dy \ -Ex /    dz \  0  /
!!
!! dEner/dt + grad( E x B ) (mind the sign!)
!!
!! where Ohm's law for Biermann battery terms give electric fields by
!! E = -gradPe/(qele * n_e) = -1/(qele * n_e)*[i*dPe/dx + j*dPe/dy + k*dPe/dz] (method 1)
!! E = kboltz * ln(Pe)  gradTe / (qele) = kboltz * LOG(Pe)/(qele) * [i*dTe/dx + j*dTe/dy + k*dTe/dz] (method 2)
!!
!! For the energy update we either compute the flux as ExB from method 1 or use the flux 
!! F = k/q (- lnPe B x gradTe + Te lnPe curlB)
!! i,j,k here are unit vectors in x,y,z directions.
!!
!! In cylindrical coords (2D) we can only have dtBphi + dzEr - drEz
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

Subroutine hy_uhd_addBiermannFluxes(blockID,blkLimitsGC,ix,iy,iz,Flux,sweepDir,dt)

  use Grid_interface, ONLY : Grid_getBlkPtr,     &
                             Grid_releaseBlkPtr, &
                             Grid_getDeltas,     &
                             Grid_getCellCoords
  use Eos_interface,  ONLY : Eos_wrapped,        &
                             Eos_getAbarZbar
  use Hydro_data,     ONLY : hy_avogadro,        &
                             hy_useBiermann,     &
                             hy_qele,            &
                             hy_biermannCoef,    &
                             hy_speedOfLight,    &
                             hy_geometry,        &
                             hy_boltz, &
                             hy_useBiermann3T, &
                             hy_useAuxEintEqn, &
                             hy_biermannSource
  use hy_slopeLimiters, ONLY : checkMedian,  &
                                   mc,           &
                                   minmod,       &
                                   vanLeer

  implicit none

#include "constants.h"
#include "Flash.h"
#include "UHD.h"


  !! Argument List ----------------------------------------------------------
  integer, INTENT(IN) :: blockID,ix,iy,iz
  integer, dimension(LOW:HIGH,MDIM),intent(IN) :: blkLimitsGC 
  real, dimension(NFLUXES), intent(INOUT) :: Flux
  integer, INTENT(IN) :: sweepDir
  real, optional, intent(IN) :: dt
  !! ----------------------------------------------------------------------

  logical :: oneTemp = .false.
  integer :: method !! 1 = smooth flow (use gradP/n) 2 = shocked flow (use lnPgradT) 
  real, dimension(MDIM) :: del
  real    :: idx,idy,idz
  real, pointer, dimension(:,:,:,:) :: U
  integer :: presVar, tempVar, eintVar
  real :: sumy,ye, nele_rght, logPe_rght, nele_left, logPe_left
  real :: nele, logPe, gradPele, gradTele
  real :: Ex, Ex2, Ey, Ey2, Ez, Ez2
  real :: Er, Er2, Ephi, Ephi2, Br, Bphi
  real :: Bx, By, Bz, jx, jy, jz
  real :: jr, jphi
  real :: jz_dl, jz_dr, jz_ul, jz_ur
  real :: Pele_left, Pele_rght, pele
  real :: Eele_left, Eele_rght, eele
  real :: Tele_left, Tele_rght, tele
  real :: dxTe, dyTe, dzTe, drTe
  real :: term1, term2, inv_dVr
#ifdef FIXEDBLOCKSIZE  
  real, dimension(GRID_IHI_GC) :: xCenter, yCenter 
#else  
  real, dimension(blkLimitsGC(HIGH,IAXIS)) :: xCenter, yCenter 
#endif  

  if (.not. hy_useBiermann) return
  if (hy_biermannSource) return

  method = 1 !!! TODO: this is bad... improve it by, maybe, adding a flag in the flash.par ??

#ifdef FLASH_UHD_3T

  if (oneTemp) then
     presVar = PRES_VAR
     tempVar = TEMP_VAR
     eintVar = EINT_VAR
  else
     presVar = PELE_VAR
     tempVar = TELE_VAR
     eintVar = EELE_VAR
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

  !! Check that we have SHOK defined to check for shock.
#ifndef SHOK_VAR  
  print *, "[hy_uhd_addBiermannFluxes]: SHOK_VAR is not defined, the solution will not converge at discontinuities!"    
#endif


  !! Compute electron number density at (i,j,k)
  !! Compute electron pressure log at (i,j,k)

  if (.not. oneTemp) then
     call Eos_getAbarZbar(U(:,ix,iy,iz), Ye=ye)
     nele_rght = ye * hy_avogadro * U(DENS_VAR,ix,iy,iz) 
  else
     nele_rght = U(DENS_VAR,ix,iy,iz)
  endif
  logPe_rght = log(U(presVar,ix,iy,iz))
  Pele_rght = U(presVar,ix,iy,iz)
  Eele_rght = U(eintVar,ix,iy,iz)*U(DENS_VAR,ix,iy,iz)
  Tele_rght = U(tempVar,ix,iy,iz)


  !! Compute BB parts and add them to flux components
  !! SWEEP DIRECTIONS and define the left density state
  !! depending on where we want to take the derivative
  !! Check for geometry to account for different vector order in
  !! cylindrical

  !! Cartesian treatment
  
  if (hy_geometry == CARTESIAN) then

    select case(sweepDir)
    case(DIR_X)

    Ex = 0.0
    Ex2 = 0.0
    Ey = 0.0
    Ey2 = 0.0
    Ez = 0.0
    Ez2 = 0.0


    if (.not. oneTemp) then
    	call Eos_getAbarZbar(U(:,ix-1,iy,iz), Ye=ye)
        nele_left = ye * hy_avogadro * U(DENS_VAR,ix-1,iy,iz)
    else
        nele_left = U(DENS_VAR,ix-1,iy,iz)
    endif
    logPe_left = log(U(presVar,ix-1,iy,iz))
    Pele_left = U(presVar,ix-1,iy,iz)
    Eele_left = U(eintVar,ix-1,iy,iz)*U(DENS_VAR,ix-1,iy,iz)
    Tele_left = U(tempVar,ix-1,iy,iz)

    !!!! Ne, ln(Pe), Pe, Eele and Tele at (ix-1/2,iy,iz)
    nele = 0.5*(nele_left + nele_rght)
    logPe = 0.5*(logPe_left + logPe_rght)
    pele = 0.5*(Pele_left + Pele_rght)
    eele = 0.5*(Eele_left + Eele_rght)
    tele = 0.5*(Tele_left + Tele_rght)


    !! face-centered B-field at (ix-1/2,iy,iz)
    Bx = (U(MAGX_VAR,ix,iy,iz) + U(MAGX_VAR,ix-1,iy,iz))*0.5
    By = (U(MAGY_VAR,ix,iy,iz) + U(MAGY_VAR,ix-1,iy,iz))*0.5
    Bz = (U(MAGZ_VAR,ix,iy,iz) + U(MAGZ_VAR,ix-1,iy,iz))*0.5

    !! 1D case : d/dy=d/dz=0
    !!!! Current density
    jx = 0.0

    !!!! Temperature gradient
    dyTe = 0.0
    dzTe = 0.0 

#if NDIM >= 2
    !! 2D case : d/dy .ne. 0 but d/dz=0
    !!!! Current density
    !! jx = dBz/dy
    jx = (U(MAGZ_VAR,ix,  iy+1,iz) - U(MAGZ_VAR,ix,  iy-1,iz) &
                +  U(MAGZ_VAR,ix-1,iy+1,iz) - U(MAGZ_VAR,ix-1,iy-1,iz))*0.25*idy

    !!!! Temperature gradient
    dyTe = (U(tempVar,ix,  iy+1,iz) - U(tempVar,ix,  iy-1,iz) &
                +  U(tempVar,ix-1,iy+1,iz) - U(tempVar,ix-1,iy-1,iz))*0.25*idy
#if NDIM == 3
    !!!! Current density
    !! jx = dBz/dy - dBy/dz
    jx = jx - (U(MAGY_VAR, ix,  iy,iz+1) - U(MAGY_VAR, ix,  iy, iz-1)&
                +  U(MAGY_VAR, ix-1,iy,iz+1) - U(MAGY_VAR, ix-1,iy, iz-1))*0.25*idz

    !!!! Temperature gradient
    dzTe = (U(tempVar, ix,  iy,iz+1) - U(tempVar, ix,  iy, iz-1)&
                +  U(tempVar, ix-1,iy,iz+1) - U(tempVar, ix-1,iy, iz-1))*0.25*idz

#endif
    !!!! endif NDIM ==3
#endif
    !!!! endif NDIM >=2

#if NDIM >= 2

      !!!! Computing Ey at (ix-1/2,iy,iz)
      !!!! dPe/dy and dTe/dy at (ix-1/2,iy,iz)
      gradPele = (U(presVar,ix  ,iy+1,iz) - U(presVar,ix  ,iy-1,iz) &
                    + U(presVar,ix-1,iy+1,iz) - U(presVar,ix-1,iy-1,iz))*0.25*idy

      gradTele = (U(tempVar,ix  ,iy+1,iz) - U(tempVar,ix  ,iy-1,iz) &
                    + U(tempVar,ix-1,iy+1,iz) - U(tempVar,ix-1,iy-1,iz))*0.25*idy

      !!!! Biermann y-electric fields at (ix-1/2,iy,iz)
      !! 1. Ey = -(dPe/dy)/eNe
      Ey = -gradPele/(hy_qele*nele)

      !! 2. Ey = kboltz*ln(Pe)*(dTe/dy)/e
      Ey2 = hy_boltz*logPe*gradTele/hy_qele

#if NDIM == 3
      !!!! Computing Ez at (ix-1/2,iy,iz)
      !!!! dPe/dz and dTe/dz at (ix-1/2,iy,iz)
      gradPele = (U(presVar,ix  ,iy,iz+1) - U(presVar,ix  ,iy,iz-1) &
                    + U(presVar,ix-1,iy,iz+1) - U(presVar,ix-1,iy,iz-1))*0.25*idz    
      gradTele = (U(tempVar,ix  ,iy,iz+1) - U(tempVar,ix  ,iy,iz-1) &
                    + U(tempVar,ix-1,iy,iz+1) - U(tempVar,ix-1,iy,iz-1))*0.25*idz 

      !!!! Biermann z-electric fields at (ix-1/2,iy,iz)
      !! 1. Ez = -(dPe/dz)/eNe
      Ez = -gradPele/(hy_qele*nele)

      !! 2. Ez = kboltz*ln(Pe)*(dTe/dz)/e
      Ez2 = hy_boltz*logPe*gradTele/hy_qele

#endif
      !! endif NDIM == 3


#ifdef SHOK_VAR   
      if(U(SHOK_VAR,ix,iy,iz) < 0.5) then
#endif   

         if (method == 1) then
            Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) + Ey  !!!! z-component of the xflux (Induction equation)
            Flux(F07MAGY_FLUX) = Flux(F07MAGY_FLUX) - Ez  !!!! y-component of the xflux (Induction equation)
            Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + Ey*Bz - Ez*By !!!! x-component of the Poynting vector (Total energy equation)
         endif 

         if (method == 2) then 
            Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) + Ey2 !!!! z-component of the xflux (Induction equation)
            Flux(F07MAGY_FLUX) = Flux(F07MAGY_FLUX) - Ez2 !!!! y-component of the xflux (Induction equation)
            term1 = -hy_boltz*logPe*(By*dzTe - Bz*dyTe)/hy_qele
            term2 = hy_boltz*tele*logPe*jx/hy_qele
            Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + term1 + term2 !!!! x-component of the Poynting vector (Total energy equation)
         endif 

         if (hy_useBiermann3T) then

         	Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) - (pele + eele)*jx/(hy_qele*nele) !!!! x-component of the electron enthalpy flux (Total energy equation)
          Flux(F12EI1A_FLUX) = Flux(F12EI1A_FLUX) - eele*jx/(hy_qele*nele)
          if (hy_useAuxEintEqn) then
            Flux(F10EINT_FLUX) = Flux(F10EINT_FLUX) - eele*jx/(hy_qele*nele)
          end if
         end if

#ifdef SHOK_VAR   
      endif
#endif


#endif
      !! endif NDIM >= 2

    case(DIR_Y)

    Ex = 0.0
    Ex2 = 0.0
    Ey = 0.0
    Ey2 = 0.0
    Ez = 0.0
    Ez2 = 0.0

    if (.not. oneTemp) then
    	call Eos_getAbarZbar(U(:,ix,iy-1,iz), Ye=ye)
        nele_left = ye * hy_avogadro * U(DENS_VAR,ix,iy-1,iz)
    else
        nele_left = U(DENS_VAR,ix,iy-1,iz)
    endif
    logPe_left = log(U(presVar,ix,iy-1,iz))
    Pele_left = U(presVar,ix,iy-1,iz)
    Eele_left = U(eintVar,ix,iy-1,iz)*U(DENS_VAR,ix,iy-1,iz)
    Tele_left = U(tempVar,ix,iy-1,iz)

    !!!! Ne, ln(Pe), Pe, Eele and Tele at (ix,iy-1/2,iz)
    nele = 0.5*(nele_left + nele_rght)
    logPe = 0.5*(logPe_left + logPe_rght)
    pele = 0.5*(Pele_left + Pele_rght)
    eele = 0.5*(Eele_left + Eele_rght)
    tele = 0.5*(Tele_left + Tele_rght)


    !! face-centered B-field at (ix,iy-1/2,iz)
    Bx = (U(MAGX_VAR,ix,iy,iz) + U(MAGX_VAR,ix,iy-1,iz))*0.5
    By = (U(MAGY_VAR,ix,iy,iz) + U(MAGY_VAR,ix,iy-1,iz))*0.5
    Bz = (U(MAGZ_VAR,ix,iy,iz) + U(MAGZ_VAR,ix,iy-1,iz))*0.5


    !!!! Current density
    !! jy = -dBz/dx
    jy = -(U(MAGZ_VAR,ix+1,iy,iz) - U(MAGZ_VAR,ix-1,iy,iz) &
                +  U(MAGZ_VAR,ix+1,iy-1,iz) - U(MAGZ_VAR,ix-1,iy-1,iz))*0.25*idx

    !!!! Temperature gradient
    dzTe = 0.0 
    dxTe = (U(tempVar,ix+1,iy,iz) - U(tempVar,ix-1,iy,iz) &
                +  U(tempVar,ix+1,iy-1,iz) - U(tempVar,ix-1,iy-1,iz))*0.25*idx

#if NDIM == 3
    !!!! Current density
    !! jy = dBx/dz - dBz/dx
    jy = jy + (U(MAGX_VAR,ix,iy,iz+1 ) - U(MAGX_VAR,ix,iy,iz-1)        & 
              +    U(MAGX_VAR,ix,iy-1,iz+1 ) - U(MAGX_VAR,ix,iy-1,iz-1))*0.25*idz

    !!!! Temperature gradient
    dzTe = (U(tempVar,ix,iy,iz+1) - U(tempVar,ix,iy,iz-1) &
                +  U(tempVar,ix,iy-1,iz+1) - U(tempVar,ix,iy-1,iz-1))*0.25*idz

#endif
      !! endif NDIM == 3

      !!!! Computing Ex at (ix,iy-1/2,iz)
      !!!! dPe/dx and dTe/dx at (ix,iy-1/2,iz)
      gradPele = (U(presVar,ix+1  ,iy,iz) - U(presVar,ix-1  ,iy,iz) &
                    + U(presVar,ix+1,iy-1,iz) - U(presVar,ix-1,iy-1,iz))*0.25*idx

      gradTele = (U(tempVar,ix+1  ,iy,iz) - U(tempVar,ix-1  ,iy,iz) &
                    + U(tempVar,ix+1,iy-1,iz) - U(tempVar,ix-1,iy-1,iz))*0.25*idx

      !!!! Biermann x-electric fields at (ix,iy-1/2,iz)
      !! 1. Ex = -(dPe/dx)/eNe
      Ex = -gradPele/(hy_qele*nele)

      !! 2. Ex = kboltz*ln(Pe)*(dTe/dx)/e
      Ex2 = hy_boltz*logPe*gradTele/hy_qele

#if NDIM == 3

      !!!! Computing Ez at (ix,iy-1/2,iz)
      !!!! dPe/dz and dTe/dz at (ix,iy-1/2,iz)
      gradPele = (U(presVar,ix  ,iy,iz+1) - U(presVar,ix  ,iy,iz-1) &
                    + U(presVar,ix,iy-1,iz+1) - U(presVar,ix,iy-1,iz-1))*0.25*idz    

      gradTele = (U(tempVar,ix  ,iy,iz+1) - U(tempVar,ix  ,iy,iz-1) &
                    + U(tempVar,ix,iy-1,iz+1) - U(tempVar,ix,iy-1,iz-1))*0.25*idz 

      !!!! Biermann z-electric fields at (ix,iy-1/2,iz)
      !! 1. Ez = -(dPe/dz)/eNe
      Ez = -gradPele/(hy_qele*nele)

      !! 2. Ez = kboltz*ln(Pe)*(dTe/dz)/e
      Ez2 = hy_boltz*logPe*gradTele/hy_qele

#endif
      !! endif NDIM == 3


#ifdef SHOK_VAR   
      if(U(SHOK_VAR,ix,iy,iz) < 0.5) then
#endif   

         if (method == 1) then
            Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) - Ex  !!!! z-component of the yflux (Induction equation)
            Flux(F06MAGX_FLUX) = Flux(F06MAGX_FLUX) + Ez  !!!! x-component of the yflux (Induction equation)
            Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + Ez*Bx - Ex*Bz !!!! y-component of the Poynting vector (Total energy equation)
         endif 

         if (method == 2) then 
            Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) - Ex2 !!!! z-component of the yflux (Induction equation)
            Flux(F06MAGX_FLUX) = Flux(F06MAGX_FLUX) + Ez2 !!!! x-component of the yflux (Induction equation)
            term1 = -hy_boltz*logPe*(Bz*dxTe - Bx*dzTe)/hy_qele
            term2 = hy_boltz*tele*logPe*jy/hy_qele
            Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + term1 + term2 !!!! y-component of the Poynting vector (Total energy equation)
         endif 

         if (hy_useBiermann3T) then

         	Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) - (pele + eele)*jy/(hy_qele*nele) !!!! y-component of the electron enthalpy flux (Total energy equation)
          Flux(F12EI1A_FLUX) = Flux(F12EI1A_FLUX) - eele*jy/(hy_qele*nele)
          if (hy_useAuxEintEqn) then
            Flux(F10EINT_FLUX) = Flux(F10EINT_FLUX) - eele*jy/(hy_qele*nele)
          end if
         end if

#ifdef SHOK_VAR   
      endif
#endif


    case(DIR_Z)

    Ex = 0.0
    Ex2 = 0.0
    Ey = 0.0
    Ey2 = 0.0
    Ez = 0.0
    Ez2 = 0.0


    if (.not. oneTemp) then
    	call Eos_getAbarZbar(U(:,ix,iy,iz-1), Ye=ye)
        nele_left = ye * hy_avogadro * U(DENS_VAR,ix,iy,iz-1)
    else
        nele_left = U(DENS_VAR,ix,iy,iz-1)
    endif
    logPe_left = log(U(presVar,ix,iy,iz-1))
    Pele_left = U(presVar,ix,iy,iz-1)
    Eele_left = U(eintVar,ix,iy,iz-1)*U(DENS_VAR,ix,iy,iz-1)
    Tele_left = U(tempVar,ix,iy,iz-1)

    !!!! Ne, ln(Pe), Pe, Eele and Tele at (ix,iy,iz-1/2)
    nele = 0.5*(nele_left + nele_rght)
    logPe = 0.5*(logPe_left + logPe_rght)
    pele = 0.5*(Pele_left + Pele_rght)
    eele = 0.5*(Eele_left + Eele_rght)
    tele = 0.5*(Tele_left + Tele_rght)

    !! face-centered B-field at (ix,iy,iz-1/2)
    Bx = (U(MAGX_VAR,ix,iy,iz) + U(MAGX_VAR,ix,iy,iz-1))*0.5
    By = (U(MAGY_VAR,ix,iy,iz) + U(MAGY_VAR,ix,iy,iz-1))*0.5
    Bz = (U(MAGZ_VAR,ix,iy,iz) + U(MAGZ_VAR,ix,iy,iz-1))*0.5

    !!!! Current density
    !! jz = dBy/dx - dBx/dy
    jz = (U(MAGY_VAR,ix+1,iy,iz)-U(MAGY_VAR,ix-1,iy,iz)      &
            + U(MAGY_VAR,ix+1,iy,iz-1)-U(MAGY_VAR,ix-1,iy,iz-1))*0.25*idx   &
            - (U(MAGX_VAR,ix,iy+1,iz  ) -U(MAGX_VAR,ix,iy-1,iz  )           &
            + U(MAGX_VAR,ix,iy+1,iz-1) -U(MAGX_VAR,ix,iy-1,iz-1))*0.25*idy

    !!!! Temperature gradient
    dyTe = (U(tempVar,ix,iy+1,iz) - U(tempVar,ix,iy-1,iz) &
                +  U(tempVar,ix,iy+1,iz-1) - U(tempVar,ix,iy-1,iz-1))*0.25*idy

    dxTe = (U(tempVar,ix+1,iy,iz) - U(tempVar,ix-1,iy,iz) &
                +  U(tempVar,ix+1,iy,iz-1) - U(tempVar,ix-1,iy,iz-1))*0.25*idx    


      !!!! Computing Ex at (ix,iy,iz-1/2)
      !!!! dPe/dx and dTe/dx at (ix,iy,iz-1/2)
      gradPele = (U(presVar,ix+1  ,iy,iz) - U(presVar,ix-1  ,iy,iz) &
                    + U(presVar,ix+1,iy,iz-1) - U(presVar,ix-1,iy,iz-1))*0.25*idx

      gradTele = (U(tempVar,ix+1  ,iy,iz) - U(tempVar,ix-1  ,iy,iz) &
                    + U(tempVar,ix+1,iy,iz-1) - U(tempVar,ix-1,iy,iz-1))*0.25*idx

      !!!! Biermann x-electric fields at (ix,iy,iz-1/2)
      !! 1. Ex = -(dPe/dx)/eNe
      Ex = -gradPele/(hy_qele*nele)

      !! 2. Ex = kboltz*ln(Pe)*(dTe/dx)/e
      Ex2 = hy_boltz*logPe*gradTele/hy_qele


      !!!! Computing Ey at (ix,iy,iz-1/2)
      !!!! dPe/dy and dTe/dy at (ix,iy,iz-1/2)
      gradPele = (U(presVar,ix  ,iy+1,iz) - U(presVar,ix  ,iy-1,iz) &
                    + U(presVar,ix,iy+1,iz-1) - U(presVar,ix,iy-1,iz-1))*0.25*idy

      gradTele = (U(tempVar,ix  ,iy+1,iz) - U(tempVar,ix  ,iy-1,iz) &
                    + U(tempVar,ix,iy+1,iz-1) - U(tempVar,ix,iy-1,iz-1))*0.25*idy

      !!!! Biermann y-electric fields at (ix,iy,iz-1/2)
      !! 1. Ey = -(dPe/dy)/eNe
      Ey = -gradPele/(hy_qele*nele)

      !! 2. Ey = kboltz*ln(Pe)*(dTe/dy)/e
      Ey2 = hy_boltz*logPe*gradTele/hy_qele


#ifdef SHOK_VAR   
      if(U(SHOK_VAR,ix,iy,iz) < 0.5) then
#endif   

         if (method == 1) then
            Flux(F06MAGX_FLUX) = Flux(F06MAGX_FLUX) - Ey  !!!! x-component of the zflux (Induction equation)
            Flux(F07MAGY_FLUX) = Flux(F07MAGY_FLUX) + Ex  !!!! y-component of the zflux (Induction equation)
            Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + Ex*By - Ey*Bx !!!! z-component of the Poynting vector (Total energy equation)
         endif 

         if (method == 2) then 
            Flux(F06MAGX_FLUX) = Flux(F06MAGX_FLUX) - Ey2 !!!! x-component of the zflux (Induction equation)
            Flux(F07MAGY_FLUX) = Flux(F07MAGY_FLUX) + Ex2 !!!! y-component of the zflux (Induction equation)
            term1 = -hy_boltz*logPe*(Bx*dyTe - By*dxTe)/hy_qele
            term2 = hy_boltz*tele*logPe*jz/hy_qele
            Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + term1 + term2 !!!! z-component of the Poynting vector (Total energy equation)
         endif 

         if (hy_useBiermann3T) then
         	Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) - (pele + eele)*jz/(hy_qele*nele) !!!! z-component of the electron enthalpy flux (Total energy equation)
          Flux(F12EI1A_FLUX) = Flux(F12EI1A_FLUX) - eele*jz/(hy_qele*nele)
          if (hy_useAuxEintEqn) then
            Flux(F10EINT_FLUX) = Flux(F10EINT_FLUX) - eele*jz/(hy_qele*nele)
          end if
         end if

#ifdef SHOK_VAR   
      endif
#endif


    end select
    	!!!! end select sweepDir

  endif !! endif cartesian

  !! Now treat cylindrical coordinates
  !! In cylindrical coords (2D) we can only have dtBphi + dzEr - drEz
  !! The remaining terms are 0 due to d/dphi=0 or Ephi \sim (gradP)_phi = 0 
  !!
  !! Notice: we cannot directly add the Ez at the R flux of Bphi since this flux
  !! will be multiplied with area and volume factors. This is the same problematic
  !! occuring with resistivity. 
  !!
  !! 
  !! Use the non source term formulation - conserve ang. field (we do not multiply
  !! the flux with areas and volumes in this case) and update the flux in this function
  !!
  !! Be careful with signs (x = r, y = z, z = phi)
  
  
  if (hy_geometry == CYLINDRICAL) then

  !! get radius information
	call Grid_getCellCoords(IAXIS,blockID, CENTER,.true.,xCenter, blkLimitsGC(HIGH,IAXIS))
  call Grid_getCellCoords(JAXIS,blockID, CENTER,.true.,yCenter, blkLimitsGC(HIGH,JAXIS))

  !! Compute Biermann parts and add them to flux components
     select case(sweepDir)

     case(DIR_X)
     !! No terms are added for 1D into x-flux (BB only works in 2D)
     
    Er = 0.0
    Er2 = 0.0
    Ephi = 0.0
    Ephi2 = 0.0
    Ez = 0.0
    Ez2 = 0.0
    jr = 0.0

#if NDIM >= 2

    if (.not. oneTemp) then
    	call Eos_getAbarZbar(U(:,ix-1,iy,iz), Ye=ye)
        nele_left = ye * hy_avogadro * U(DENS_VAR,ix-1,iy,iz)
    else
        nele_left = U(DENS_VAR,ix-1,iy,iz)
    endif
    logPe_left = log(U(presVar,ix-1,iy,iz))
    Pele_left = U(presVar,ix-1,iy,iz)
    Eele_left = U(eintVar,ix-1,iy,iz)*U(DENS_VAR,ix-1,iy,iz)
    Tele_left = U(tempVar,ix-1,iy,iz)

    !!!! Ne, ln(Pe), Pe, Eele and Tele at (ix-1/2,iy,iz)
    nele = 0.5*(nele_left + nele_rght)
    logPe = 0.5*(logPe_left + logPe_rght)
    pele = 0.5*(Pele_left + Pele_rght)
    eele = 0.5*(Eele_left + Eele_rght)
    tele = 0.5*(Tele_left + Tele_rght)


    !! face-centered B-field at (ix-1/2,iy,iz)
    Br = (U(MAGX_VAR,ix,iy,iz) + U(MAGX_VAR,ix-1,iy,iz))*0.5
    Bz = (U(MAGY_VAR,ix,iy,iz) + U(MAGY_VAR,ix-1,iy,iz))*0.5
    Bphi = (U(MAGZ_VAR,ix,iy,iz) + U(MAGZ_VAR,ix-1,iy,iz))*0.5

    !! Compute current density
    !! Here we need only jr
    !! WARNING: "real" cylindrical coordinates below...
    !! jr = 0 (1D) or -dBphi/dz (2D)
    !! jphi = - dBz/dr (1D) or dBr/dz - dBz/dr (2D)
    !! jz = 1/r*d(r*Bphi)/dr (1D)
    jr = -(U(MAGZ_VAR,ix,  iy+1,iz) - U(MAGZ_VAR,ix,  iy-1,iz) &
                +  U(MAGZ_VAR,ix-1,iy+1,iz) - U(MAGZ_VAR,ix-1,iy-1,iz))*0.25*idy   !! TODO: check this, do I need to take care of the fact that Bphi changes sign

    !!!! Temperature gradient - Here we need only dTe/dz
    gradTele = (U(tempVar,ix,  iy+1,iz) - U(tempVar,ix,  iy-1,iz) &
                +  U(tempVar,ix-1,iy+1,iz) - U(tempVar,ix-1,iy-1,iz))*0.25*idy


    !!!! Pressure gradient - Here we need only dPe/dz
    gradPele = (U(presVar,ix  ,iy+1,iz) - U(presVar,ix  ,iy-1,iz) &
                    + U(presVar,ix-1,iy+1,iz) - U(presVar,ix-1,iy-1,iz))*0.25*idy


    !!!! Biermann z-electric fields at (ix-1/2,iy,iz)
    !! 1. Ez = -(dPe/dz)/eNe
    Ez = -gradPele/(hy_qele*nele)

    !! 2. Ez = kboltz*ln(Pe)*(dTe/dz)/e
    Ez2 = hy_boltz*logPe*gradTele/hy_qele

#ifdef SHOK_VAR      
      if(U(SHOK_VAR,ix,iy,iz) < 0.5) then
#endif   

         if (method == 1) then
            Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) - Ez  !!!! phi-component of the rflux (Induction equation)
            Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) - Ez*Bphi !!!! r-component of the Poynting vector (Total energy equation)
         endif 

         if (method == 2) then 
            Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) - Ez2 !!!! phi-component of the rflux (Induction equation)
            term1 = -hy_boltz*logPe*Bphi*gradTele/hy_qele
            term2 = hy_boltz*tele*logPe*jr/hy_qele
            Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + term1 + term2 !!!! r-component of the Poynting vector (Total energy equation)
         endif 

         if (hy_useBiermann3T) then
         	Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) - (pele + eele)*jr/(hy_qele*nele) !!!! r-component of the electron enthalpy flux (Total energy equation)
          Flux(F12EI1A_FLUX) = Flux(F12EI1A_FLUX) - eele*jr/(hy_qele*nele)  !! TODO: IS IT A GOOD IDEA ?
          if (hy_useAuxEintEqn) then
            Flux(F10EINT_FLUX) = Flux(F10EINT_FLUX) - eele*jr/(hy_qele*nele)
          end if
         end if

#ifdef SHOK_VAR   
      endif
#endif



#endif 
     !!! endif NDIM >= 2


    case(DIR_Y)

    Er = 0.0
    Er2 = 0.0
    Ephi = 0.0
    Ephi2 = 0.0
    Ez = 0.0
    Ez2 = 0.0
    jr = 0.0

    if (.not. oneTemp) then
    	call Eos_getAbarZbar(U(:,ix,iy-1,iz), Ye=ye)
        nele_left = ye * hy_avogadro * U(DENS_VAR,ix,iy-1,iz)
    else
        nele_left = U(DENS_VAR,ix,iy-1,iz)
    endif
    logPe_left = log(U(presVar,ix,iy-1,iz))
    Pele_left = U(presVar,ix,iy-1,iz)
    Eele_left = U(eintVar,ix,iy-1,iz)*U(DENS_VAR,ix,iy-1,iz)
    Tele_left = U(tempVar,ix,iy-1,iz)

    !!!! Ne, ln(Pe), Pe, Eele and Tele at (ix,iy-1/2,iz)
    nele = 0.5*(nele_left + nele_rght)
    logPe = 0.5*(logPe_left + logPe_rght)
    pele = 0.5*(Pele_left + Pele_rght)
    eele = 0.5*(Eele_left + Eele_rght)
    tele = 0.5*(Tele_left + Tele_rght)


    !! face-centered B-field at (ix,iy-1/2,iz)
    Br = (U(MAGX_VAR,ix,iy,iz) + U(MAGX_VAR,ix,iy-1,iz))*0.5
    Bz = (U(MAGY_VAR,ix,iy,iz) + U(MAGY_VAR,ix,iy-1,iz))*0.5
    Bphi = (U(MAGZ_VAR,ix,iy,iz) + U(MAGZ_VAR,ix,iy-1,iz))*0.5


    !! Compute current density
    !! Here we need only jz
    !! WARNING: "real" cylindrical coordinates below...
    !! jr = 0 (1D) or -dBphi/dz (2D)
    !! jphi = - dBz/dr (1D) or dBr/dz - dBz/dr (2D)
    !! jz = 1/r*d(r*Bphi)/dr (1D)

    !!!! To compute the z-current at the z-interface with compute the four intermediate currents:
    !!!! Z-current in upper left
    inv_dVr = xCenter(ix)*xCenter(ix) - xCenter(ix-1)*abs(xCenter(ix-1))
    inv_dVr = 2.0/inv_dVr

    jz_ul = (U(MAGZ_VAR,ix  ,iy,iz)*xCenter(ix) &
             -  U(MAGZ_VAR,ix-1,iy,iz)*abs(xCenter(ix-1)))*inv_dVr

    !!!! Z-current in lower left (same inv_dVr than above)
    jz_dl = (U(MAGZ_VAR,ix  ,iy-1,iz)*xCenter(ix) &
             -  U(MAGZ_VAR,ix-1,iy-1,iz)*abs(xCenter(ix-1)))*inv_dVr

    !!!! Z-current in upper right
    inv_dVr = xCenter(ix+1)*xCenter(ix+1) - xCenter(ix)*abs(xCenter(ix))
    inv_dVr = 2.0/inv_dVr

    jz_ur = (U(MAGZ_VAR,ix+1  ,iy,iz)*xCenter(ix+1) &
             -  U(MAGZ_VAR,ix,iy,iz)*abs(xCenter(ix)))*inv_dVr

    !!!! Z-current in lower right (same inv_dVr than above)
    jz_dr = (U(MAGZ_VAR,ix+1  ,iy-1,iz)*xCenter(ix+1) &
             -  U(MAGZ_VAR,ix,iy-1,iz)*abs(xCenter(ix)))*inv_dVr

    !!!! Computation of the z-current on the correct interface
    jz = 0.25*(jz_dl + jz_dr + jz_ul + jz_ur)

    !!!!!!! Computing a, I think, better version. MAYBE TO REMOVE
    jz_dl = ( U(MAGZ_VAR,ix+1,iy,iz) - U(MAGZ_VAR,ix-1,iy,iz) )*0.5*idx + U(MAGZ_VAR,ix,iy,iz)/xCenter(ix)
    jz_dr = ( U(MAGZ_VAR,ix+1,iy-1,iz) - U(MAGZ_VAR,ix-1,iy-1,iz) )*0.5*idx + U(MAGZ_VAR,ix,iy-1,iz)/xCenter(ix)

    jz = 0.5*(jz_dl + jz_dr)

    !!!! Temperature gradient - Here we need only dTe/dr
    gradTele = (U(tempVar,ix+1,  iy,iz) - U(tempVar,ix-1,  iy,iz) &
                +  U(tempVar,ix+1,iy-1,iz) - U(tempVar,ix-1,iy-1,iz))*0.25*idx


    !!!! Pressure gradient - Here we need only dPe/dr
    gradPele = (U(presVar,ix+1,iy,iz) - U(presVar,ix-1,iy,iz) &
                    + U(presVar,ix+1,iy-1,iz) - U(presVar,ix-1,iy-1,iz))*0.25*idx


    !!!! Biermann r-electric fields at (ix,iy-1/2,iz)
    !! 1. Er = -(dPe/dr)/eNe
    Er = -gradPele/(hy_qele*nele)

    !! 2. Er = kboltz*ln(Pe)*(dTe/dr)/e
    Er2 = hy_boltz*logPe*gradTele/hy_qele

#ifdef SHOK_VAR   
      if(U(SHOK_VAR,ix,iy,iz) < 0.5) then
#endif   
         if (method == 1) then
            Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) + Er  !!!! phi-component of the zflux (Induction equation)
            Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + Er*Bphi !!!! z-component of the Poynting vector (Total energy equation)
         endif 

         if (method == 2) then 
            Flux(F08MAGZ_FLUX) = Flux(F08MAGZ_FLUX) + Er2 !!!! phi-component of the zflux (Induction equation)
            term1 = hy_boltz*logPe*Bphi*gradTele/hy_qele
            term2 = hy_boltz*tele*logPe*jz/hy_qele
            Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) + term1 + term2 !!!! z-component of the Poynting vector (Total energy equation)
         endif 

         if (hy_useBiermann3T) then
         	Flux(F05ENER_FLUX) = Flux(F05ENER_FLUX) - (pele + eele)*jz/(hy_qele*nele) !!!! z-component of the electron enthalpy flux (Total energy equation)
          Flux(F12EI1A_FLUX) = Flux(F12EI1A_FLUX) - eele*jz/(hy_qele*nele)  !! TODO: IS IT A GOOD IDEA ?
          if (hy_useAuxEintEqn) then
            Flux(F10EINT_FLUX) = Flux(F10EINT_FLUX) - eele*jz/(hy_qele*nele)
          end if
         end if

#ifdef SHOK_VAR   
      endif
#endif


     end select

  end if
  	!! end if hy_geometry == CYLINDRICAL


  if ((hy_geometry .ne. CYLINDRICAL) .and. (hy_geometry .ne. CARTESIAN)) then
      print *, &
        "[hy_uhd_addBiermannFluxes]: Biermann Battery only works for either Cartesian or Cylindircal coordinates!" 
  endif
  !! Release pointer
  call Grid_releaseBlkPtr(blockID,U,CENTER)


#endif 
  ! end of #ifdef FLASH_UHD_3T

End Subroutine hy_uhd_addBiermannFluxes
