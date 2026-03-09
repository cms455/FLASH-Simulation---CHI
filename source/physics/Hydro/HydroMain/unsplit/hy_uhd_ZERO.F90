!!****if* source/physics/Hydro/HydroMain/unsplit/hy_uhd_ZERO
!!
!! NAME
!!
!!  hy_uhd_ZERO
!!
!! SYNOPSIS
!!
!!  hy_uhd_ZERO( integer(IN) :: dir,
!!                 real(IN)    :: Vm(HY_VARINUMMAX),
!!                 real(IN)    :: Vp(HY_VARINUMMAX),
!!                 real(OUT)   :: Fstar(HY_VARINUM1),
!!                 real(OUT)   :: speed,
!!                 integer(OUT):: ierr)
!!
!! ARGUMENTS
!!
!!  dir    - a spatial direction for which the flux is being considered and computed
!!  Vm     - primitive variable for left state
!!            (DENS,VELX,VELY,VELZ,PRES,MAGX,MAGY,MAGZ + GAMC,GAME,EINT,TEMP)
!!  Vp     - primitive variable for right state
!!            (DENS,VELX,VELY,VELZ,PRES,MAGX,MAGY,MAGZ + GAMC,GAME,EINT,TEMP)
!!  Fstar  - computed flux data
!!            (includes face pressure at the end)
!!  speed  - fastest signal velocity to compute dt
!!  ierr   - a flag to check unphysical negative state (0 is ok; 1 is bad)
!!
!! DESCRIPTION
!! 
!!   This routine computes zero ideal fluxes.
!!
!!***

Subroutine hy_uhd_ZERO(dir,Vm,Vp,Fstar,speed,ierr)

  use hy_uhd_interface, ONLY : hy_uhd_prim2con,hy_uhd_prim2flx
  use Driver_interface, ONLY : Driver_abortFlash

  implicit none

#include "constants.h"
#include "Flash.h"
#include "UHD.h"

  !! Arguments type declaration -----------
  integer, intent(IN) :: dir
  real, dimension(HY_VARINUMMAX), intent(IN)  :: Vm, Vp
  real, dimension(HY_VARINUM1),    intent(OUT) :: Fstar
  real,    intent(OUT) :: speed
  integer, intent(OUT) :: ierr
  !! --------------------------------------

  integer :: hyEndVar,hyEndFlux

  ! Set index range depending on hydro or MHD
  hyEndVar  = HY_ENER
  hyEndFlux = HY_ENER_FLUX+1
#ifdef FLASH_USM_MHD /* for USM-MHD */
  hyEndVar  = HY_MAGZ
  hyEndFlux = HY_MAGZ_FLUX+1
#elif defined(FLASH_UGLM_MHD)
  hyEndVar  = HY_GLMP
  hyEndFlux = HY_GLMP_FLUX
#endif


  ! Set no error to begin with
  ierr = 0

  speed = 0.

  Fstar(F01DENS_FLUX:hyEndFlux) = 0.0

End Subroutine hy_uhd_ZERO
