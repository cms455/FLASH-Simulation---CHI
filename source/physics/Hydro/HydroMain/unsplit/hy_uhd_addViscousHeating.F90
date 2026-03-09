!!****if* source/physics/Hydro/HydroMain/unsplit/hy_uhd_addViscousHeating
!!
!! NAME
!!
!!  hy_uhd_addViscousHeating
!!
!!
!! SYNOPSIS
!!
!! hy_uhd_addViscousHeating(blockID,blkLimitsGC,ix,iy,iz,QVisc,mu)
!!
!! hy_uhd_addViscousHeating(integer(IN) :: blockID,
!!                            integer(IN) :: blkLimitsGC(LOW:HIGH,MDIM),
!!                            integer(IN) :: ix,
!!                            integer(IN) :: iy,
!!                            integer(IN) :: iz,
!!                            real(INOUT) :: QVisc,
!!                            real(IN)    :: mu)                            
!!
!!
!! DESCRIPTION
!!
!!  Adds Viscous heating terms.
!!
!!
!! ARGUMENTS
!!
!!  blockID     - a local blockID
!!  blkLimitsGC - an array that holds the lower and upper indices of the section
!!                of block with the guard cells
!!  ix,iy,iz    - indices of the line along which the sweep is made
!!  QVisc        - heating source for internal energy and ion energy
!!  mu          - dynamic viscosity
!!
!!***

!!REORDER(4): U

Subroutine hy_uhd_addViscousHeating(blockID,blkLimitsGC,ix,iy,iz,QVisc,mu)

  use Grid_interface, ONLY : Grid_getBlkPtr,     &
                             Grid_releaseBlkPtr, &
                             Grid_getDeltas,     &
                             Grid_getCellCoords

  use Hydro_data, ONLY: hy_geometry
  use Diffuse_interface, ONLY: Diffuse_getQVisc


  implicit none

#include "constants.h"
#include "Flash.h"
#include "UHD.h"



  !! Argument List ----------------------------------------------------------
  integer, INTENT(IN) :: blockID,ix,iy,iz
  integer, dimension(LOW:HIGH,MDIM),intent(IN) :: blkLimitsGC 
  real, intent(INOUT) :: QVisc
  real, intent(IN)    :: mu

  !! ----------------------------------------------------------------------
  real :: a,b,c,d,e,f
  real :: dvxdx, dvydx, dvzdx, &
          dvxdy, dvydy, dvzdy, &
          dvxdz, dvydz, dvzdz
  real    :: idx,idy,idz
  real, dimension(MDIM) :: del, idel
  real, pointer, dimension(:,:,:,:) :: U
  real, dimension(blkLimitsGC(LOW,IAXIS):blkLimitsGC(HIGH,IAXIS)) :: xCenter  
  integer :: nvars

  nvars = 3

  !! Get deltas
  call Grid_getDeltas(blockID,del)
  idel(1:NDIM) = 1./del(1:NDIM)

  !! Get pointer
  call Grid_getBlkPtr(blockID,U,CENTER)

  if (hy_geometry == CYLINDRICAL) then
     call Grid_getCellCoords(IAXIS,blockID, CENTER,.true.,xCenter, blkLimitsGC(HIGH,IAXIS)- blkLimitsGC(LOW,IAXIS)+1)
     call Diffuse_getQVisc(nvars,U,ix,iy,iz,idel,QVisc,xCenter(ix),mu=mu)
  else
     call Diffuse_getQVisc(nvars,U,ix,iy,iz,idel,QVisc,mu=mu)
  end if

!! Below is previous approach, commented out 
#if (0)
  idx=1./del(DIR_X)
  if (NDIM >= 2) then
     idy=1./del(DIR_Y)
     if (NDIM == 3) then
        idz=1./del(DIR_Z)
     endif
  endif

  !! Initalize derivatives to zero
  dvxdx = 0. ; dvydx = 0. ; dvzdx = 0.
  dvxdy = 0. ; dvydy = 0. ; dvzdy = 0.
  dvxdz = 0. ; dvydz = 0. ; dvzdz = 0.

  if (hy_geometry == CARTESIAN) then
     !! 1D case: d/dy=d/dz=0

     dvxdx = (U(VELX_VAR,ix+1,iy,iz) - U(VELX_VAR,ix-1,iy,iz))*idx*0.5
     dvydx = (U(VELY_VAR,ix+1,iy,iz) - U(VELY_VAR,ix-1,iy,iz))*idx*0.5
     dvzdx = (U(VELZ_VAR,ix+1,iy,iz) - U(VELZ_VAR,ix-1,iy,iz))*idx*0.5

#if NDIM >= 2 
     !!2D case: d/dy .ne. 0 but d/dz = 0

     dvxdy = ((U(VELX_VAR,ix,iy+1,iz) - U(VELX_VAR,ix,iy-1,iz))*idy*0.5)
     dvydy = ((U(VELY_VAR,ix,iy+1,iz) - U(VELY_VAR,ix,iy-1,iz))*idy*0.5)
     dvzdy = ((U(VELZ_VAR,ix,iy+1,iz) - U(VELZ_VAR,ix,iy-1,iz))*idy*0.5)

#if NDIM == 3
     !!3D case

     dvxdz = ((U(VELX_VAR,ix,iy,iz+1) - U(VELX_VAR,ix,iy,iz-1))*idz*0.5)
     dvydz = ((U(VELY_VAR,ix,iy,iz+1) - U(VELY_VAR,ix,iy,iz-1))*idz*0.5)
     dvzdz = ((U(VELZ_VAR,ix,iy,iz+1) - U(VELZ_VAR,ix,iy,iz-1))*idz*0.5)

#endif
#endif
  endif   !! if CARTESIAN

  !! Define components of viscosity tensor tau (without mu)
  !! See Molvig+ (2014) Eqn 127
  !!     | a   b   c |
  !!     | b   d   e |     
  !!     | c   e   f |

  !a = 4/3*(partial_x U_x) - 2/3*(partial_y U_y + partial_z U_z)
  a = 4./3.*dvxdx - 2./3.*(dvydy + dvzdz)

  !b = partial_x U_y + partial_y U_x
  b = dvydx + dvxdy

  !c = partial_x U_z + partial_z U_x
  c = dvzdx + dvxdz

  !d = 4/3*(partial_y U_y) - 2/3*(partial_x U_x + partial_z U_z)
  d = 4./3.*dvydy - 2./3.*(dvxdx + dvzdz)

  !e = partial_y U_z + partial_z U_y
  e = dvzdy + dvydz

  !f = 4/3*(partial_z U_z) - 2/3*(partial_x U_x + partial_y U_y)
  f = 4./3.*dvzdz - 2./3.*(dvxdx + dvydy)


  !! QVisc = mu*(tau : tau)  (double dot product)
  !! See Molvig+ (2014) Eqn 132
  QVisc = mu*(a**2 + d**2 + f**2 + 2.*(b**2 + c**2 + e**2))
#endif

  !! Release pointer
  call Grid_releaseBlkPtr(blockID,U,CENTER)

End Subroutine hy_uhd_addViscousHeating
