!!****if* source/physics/Hydro/HydroMain/unsplit/MHD_StaggeredMesh/hy_uhd_getFaceCurrents
!!
!! NAME
!!
!!  hy_uhd_getFaceCurrents
!!
!!
!! SYNOPSIS
!!
!!  hy_uhd_getFaceCurrents(  real, pointer :: U,
!!                          integer(IN) :: blkLimitsGC(LOW:HIGH,MDIM),
!!                          integer(IN)    :: i,
!!                          integer(IN)    :: j,
!!                          integer(IN)    :: k,
!!                          integer(IN)    :: dir,
!!                            real(IN)     :: idx,
!!                            real(IN)     :: idy,
!!                            real(IN)     :: idz,
!!                            real(OUT)    :: jx,
!!                            real(OUT)    :: jy,
!!                            real(OUT)    :: jz,
!!                          real, optional :: xCenter,
!!                        logical,optional :: skipFl)
!!
!! ARGUMENTS
!!
!!  solnVec     - UNK array
!!  blkLimitsGC - an array that holds the lower and upper indices of the section 
!!                of block with the guard cells 
!!   dir        - sweep direction
!!   i,j,k      - indices
!!   idx        - 1/dx
!!   idy        - 1/dy
!!   idz        - 1/dz
!!   jx         - face current for x direction
!!   jy         - face current for y direction
!!   jz         - face current for z direction
!!   xCenter    - r-position for Cylindrical geometry
!!
!! DESCRIPTION
!!
!! Calculate face-valued currents jx, jy, jz.
!! Works for 1D, 2D, 3D Cartesian, and 1D, 2D Cylindrical
!!
!!***

Subroutine hy_uhd_getFaceCurrents(U, blkLimitsGC, i,j,k, dir, idx,idy,idz, jx, jy, jz, xCenter, skipFl)
  use Hydro_data, ONLY: hy_geometry,  &
                        hy_boltz,     &
                        hy_qele,      &
                        hy_avogadro,  &
                        hy_mele, &
                        hy_currFlMode, &
                        hy_currFlCoef
  use Eos_interface,  ONLY :  Eos_getAbarZbar
  use Driver_interface, ONLY : Driver_abortFlash

  implicit none

#include "Flash.h"
#include "constants.h"
#include "UHD.h"

  real, pointer, dimension(:,:,:,:) :: U
  integer, dimension(LOW:HIGH,MDIM),intent(IN) :: blkLimitsGC 
  integer, intent(IN) :: i, j, k, dir
  real, intent(IN) :: idx, idy, idz
  real, intent(OUT) :: jx, jy, jz
#ifdef FIXEDBLOCKSIZE  
  real, optional, dimension(GRID_IHI_GC), intent(IN) :: xCenter  
#else  
  real, optional, dimension(blkLimitsGC(HIGH,IAXIS)), intent(IN) :: xCenter  
#endif   
  logical, optional, intent(IN) :: skipFl

  real :: inv_dVr   !! 2/(rp*abs(rp) - rm*abs(rm))
  real :: dxBy, dxBz, dyBx, dyBz, dzBx, dzBy

  real :: sumy,ye, nele_rght, Tele_rght, nele_left, Tele_left
  real :: nele, tele, jMag
  integer :: tempVar

  jx = 0.0
  jy = 0.0
  jz = 0.0

#ifdef FLASH_UHD_3T
  tempVar = TELE_VAR
#else
  tempVar = TEMP_VAR
#endif

  !! Compute electron number density at (i,j,k)
  !! Compute electron pressure log at (i,j,k)
  call Eos_getAbarZbar(U(:,i,j,k), Ye=ye)
  nele_rght = ye * hy_avogadro * U(DENS_VAR,i,j,k) 
  Tele_rght = U(tempVar,i,j,k)
  !! Cartesian treatment
  if (hy_geometry == CARTESIAN) then
     select case(dir)
     case(DIR_X)

        call Eos_getAbarZbar(U(:,i-1,j,k), Ye=ye)
        nele_left = ye * hy_avogadro * U(DENS_VAR,i-1,j,k) 
        Tele_left = U(tempVar,i-1,j,k)
        !! curlB = (dBz/dy - dBy/dz) xhat
        !!         (dBx/dz - dBz/dx) yhat
        !!         (dBy/dx - dBx/dy) zhat

        !! 1D case : d/dy=d/dz=0
     !! jy = -dBz/dx
        jy = -(U(MAGZ_VAR,i,j,k)-U(MAGZ_VAR,i-1,j,k))*idx
     !! jz = dBy/dx
        jz =  (U(MAGY_VAR,i,j,k)-U(MAGY_VAR,i-1,j,k))*idx
#if NDIM >= 2
     !! 2D case : d/dy .ne. 0 but d/dz=0
     !! jx = dBz/dy
        jx = (U(MAGZ_VAR,i,  j+1,k) - U(MAGZ_VAR,i,  j-1,k) &
                +  U(MAGZ_VAR,i-1,j+1,k) - U(MAGZ_VAR,i-1,j-1,k))*0.25*idy
     !! jz = dBy/dx - dBx/dy
        jz = jz - (U(MAGX_VAR,i,  j+1,k) - U(MAGX_VAR,i,  j-1,k) &
                +  U(MAGX_VAR,i-1,j+1,k) - U(MAGX_VAR,i-1,j-1,k))*0.25*idy 
#if NDIM == 3
     !! jx = dBz/dy - dBy/dz
        jx = jx - (U(MAGY_VAR, i,  j,k+1) - U(MAGY_VAR, i,  j, k-1)&
                +  U(MAGY_VAR, i-1,j,k+1) - U(MAGY_VAR, i-1,j, k-1))*0.25*idz
     !! jy = dBx/dz - dBz/dx
        jy = jy + (U(MAGX_VAR, i,  j,k+1) - U(MAGX_VAR, i,  j, k-1)&
                +  U(MAGX_VAR, i-1,j,k+1) - U(MAGX_VAR, i-1,j, k-1))*0.25*idz
#endif
#endif

     case(DIR_Y)

        call Eos_getAbarZbar(U(:,i,j-1,k), Ye=ye)
        nele_left = ye * hy_avogadro * U(DENS_VAR,i,j-1,k) 
        Tele_left = U(tempVar,i,j-1,k)
        !! 2D case : d/dy .ne. 0 but d/dz=0
     !! jx = dBz/dy
        jx = (U(MAGZ_VAR,i,j,k) - U(MAGZ_VAR,i,j-1,k))*idy

     !! jy = -dBz/dx
        jy = -(U(MAGZ_VAR,i+1,j,k) - U(MAGZ_VAR,i-1,j,k) &
                +  U(MAGZ_VAR,i+1,j-1,k) - U(MAGZ_VAR,i-1,j-1,k))*0.25*idx

     !! jz = dBy/dx - dBx/dy
        jz = - (U(MAGX_VAR,i  ,j  ,k ) - U(MAGX_VAR,i  ,j-1,k))*idy &
             + (U(MAGY_VAR,i+1,j  ,k ) - U(MAGY_VAR,i-1,j  ,k)      & 
             +  U(MAGY_VAR,i+1,j-1,k ) - U(MAGY_VAR,i-1,j-1,k))*0.25*idx



#if NDIM == 3
     !! jx = dBz/dy - dBy/dz
        jx = jx - (U(MAGY_VAR,i,j,k+1 ) - U(MAGY_VAR,i,j,k-1)        & 
              +    U(MAGY_VAR,i,j-1,k+1 ) - U(MAGY_VAR,i,j-1,k-1))*0.25*idz   !!! ATTENTION: dans hy_uhd_addResistiveFluxes cetait idx au lieu de idz

     !! jy = dBx/dz - dBz/dx
        jy = jy + (U(MAGX_VAR,i,j,k+1 ) - U(MAGX_VAR,i,j,k-1)        & 
              +    U(MAGX_VAR,i,j-1,k+1 ) - U(MAGX_VAR,i,j-1,k-1))*0.25*idz

#endif

     case(DIR_Z)

        call Eos_getAbarZbar(U(:,i,j,k-1), Ye=ye)
        nele_left = ye * hy_avogadro * U(DENS_VAR,i,j,k-1) 
        Tele_left = U(tempVar,i,j,k-1)
        !! jx = dBz/dy - dBy/dz
        jx = (U(MAGZ_VAR,i,j+1,k  ) -U(MAGZ_VAR,i,j-1,k  )           &
            + U(MAGZ_VAR,i,j+1,k-1) -U(MAGZ_VAR,i,j-1,k-1))*0.25*idy &
            -(U(MAGY_VAR,i,j  ,k  ) -U(MAGY_VAR,i,j  ,k-1))*idz

        !! jy = dBx/dz - dBz/dx
        jy = (U(MAGX_VAR,i  ,j,k  )-U(MAGX_VAR,i  ,j,k-1))*idz &
            -(U(MAGZ_VAR,i+1,j,k  )-U(MAGZ_VAR,i-1,j,k  )      &
            + U(MAGZ_VAR,i+1,j,k-1)-U(MAGZ_VAR,i-1,j,k-1))*0.25*idx

        !! jz = dBy/dx - dBx/dy
        jz = - (U(MAGX_VAR,i,j+1  ,k ) - U(MAGX_VAR,i,j-1  ,k)      & 
             +  U(MAGY_VAR,i,j+1,k-1 ) - U(MAGY_VAR,i,j-1,k-1))*0.25*idy &
             + (U(MAGY_VAR,i+1,j  ,k ) - U(MAGY_VAR,i-1,j  ,k)      & 
             +  U(MAGY_VAR,i+1,j,k-1 ) - U(MAGY_VAR,i-1,j,k-1))*0.25*idx

     end select  !! dir
  endif  !! hy_geometry == CARTESIAN


  !! Cylindrical treatment
  if (hy_geometry == CYLINDRICAL) then
     select case(dir)
     case (DIR_X) ! R-direction

        call eos_getabarzbar(u(:,i-1,j,k), ye=ye)
        nele_left = ye * hy_avogadro * u(DENS_VAR,i-1,j,k) 
        Tele_left = u(tempVar,i-1,j,k)
        !! Notice that X == R, Y == Z, Z == PHI. Be aware of signs
        !! when calculating curls (i.e. when calculating j)
        !!
        !! Physical coordinates:
        !!    curlB = (1/r*dBz/dphi - dBphi/dz) rhat
        !!           1/r*(drBphi/dr - dBr/dphi) zhat
        !!            (    dBr/dz   - dBz/dr  ) phihat
        !!
        !! Flash coordinates:
        !!    curlB = (1/r*dBy/dz - dBz/dy) xhat
        !!           1/r*(drBz/dx - dBx/dz) yhat
        !!               (dBx/dy  - dBy/dx) zhat

        !! 1D case : d/dy=d/dz=0
        !! jy = 1/r d/dr (r*Bz)
        inv_dVr = xCenter(i)*xCenter(i) - xCenter(i-1)*abs(xCenter(i-1))
        inv_dVr = 2.0/inv_dVr
        
        dxBz = (U(MAGZ_VAR,i  ,j,k)*xCenter(i) &
             -  U(MAGZ_VAR,i-1,j,k)*abs(xCenter(i-1)))*inv_dVr

        !! jz = - dBy/dx    
        dxBy = (U(MAGY_VAR,i,j,k)-U(MAGY_VAR,i-1,j,k))*idx

        dyBx = 0.0
        dzBx = 0.0
        dyBz = 0.0
        dzBy = 0.0
      
#if NDIM >= 2
     !! 2D case : d/dy .ne. 0 but d/dz=0
     !! jx = dBz/dy
        dyBz = (U(MAGZ_VAR,i,  j+1,k) - U(MAGZ_VAR,i,  j-1,k) &
                  +  U(MAGZ_VAR,i-1,j+1,k) - U(MAGZ_VAR,i-1,j-1,k))*0.25*idy

     !! jz = dBx/dy - dBy/dx
        dyBx =  (U(MAGX_VAR,i,  j+1,k) - U(MAGX_VAR,i,  j-1,k) &
              +  U(MAGX_VAR,i-1,j+1,k) - U(MAGX_VAR,i-1,j-1,k))*0.25*idy 
#endif
        jx = dzBy - dyBz
        jy = dxBz - dzBx
        jz = dyBx - dxBy

     case (DIR_Y)

        call eos_getabarzbar(u(:,i,j-1,k), ye=ye)
        nele_left = ye * hy_avogadro * u(DENS_VAR,i,j-1,k) 
        Tele_left = u(tempVar,i,j-1,k)
        !! jx = - dBz/dy
        dyBz = (U(MAGZ_VAR,i,j,k) - U(MAGZ_VAR,i,j-1,k))*idy

        !! jy = 1/r d/dr (r*Bz) = 2*d(r*Bz)/d(r**2)
        inv_dVr = xCenter(i+1)*xCenter(i+1) - xCenter(i-1)*abs(xCenter(i-1))
        inv_dVr = 2.0/inv_dVr
        
        dxBz = (U(MAGZ_VAR,i+1,j,k)*xCenter(i+1)   - U(MAGZ_VAR,i-1,j,k)*abs(xCenter(i-1)) &
             +  U(MAGZ_VAR,i+1,j-1,k)*xCenter(i+1) - U(MAGZ_VAR,i-1,j-1,k)*abs(xCenter(i-1)))*0.5*inv_dVr

        !! jz = dBx/dy - dBy/dx
        dyBx = (U(MAGX_VAR,i,j,k) - U(MAGX_VAR,i,j-1,k))*idy
        dxBy = (U(MAGY_VAR,i+1,j,k)   - U(MAGY_VAR,i-1,j,k)      &  
             +  U(MAGY_VAR,i+1,j-1,k) - U(MAGY_VAR,i-1,j-1,k))*0.25*idx

        dzBx = 0.0
        dzBy = 0.0 
   
        jx = dzBy - dyBz
        jy = dxBz - dzBx
        jz = dyBx - dxBy

     end select  !! dir
  endif  !! hy_geometry == CYLINDRICAL


  if (present(skipFl)) then
     if (skipFl) return
  end if

  if (hy_currFlMode == FL_NONE) return

  !! Limit the current
  nele = 0.5*(nele_left + nele_rght)
  tele = 0.5*(Tele_left + Tele_rght)
  jMag = sqrt(jx**2+jy**2+jz**2) / &
      (hy_currFlCoef*nele*hy_qele*sqrt(hy_boltz*tele/hy_mele))
  select case(hy_currFlMode)
    case(FL_HARMONIC)
       jMag = 1.0 / (1.0 + jMag)
    case(FL_MINMAX)
       jMag = 1.0 / max(1.0, jMag)
    case(FL_LARSEN)
       jMag = 1.0 / sqrt(1.0 + jMag**2)
    case DEFAULT
       call Driver_abortFlash("[hy_uhd_getFaceCurrents] Invalid Flux limiter type")
  end select

  jx = jx * jMag
  jy = jy * jMag
  jz = jz * jMag

end subroutine hy_uhd_getFaceCurrents
