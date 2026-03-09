!!****if* source/physics/Diffuse/DiffuseMain/Unsplit/Diffuse_getQVisc
!!
!! NAME
!!
!!  Diffuse_getQVisc
!!
!! SYNOPSIS
!!
!!  call Diffuse_getQVisc (integer(IN)    :: nvars,
!!                         real, pointer  :: solnVec(:,:,:,:),
!!                         integer(IN)    :: i,j,k,
!!                         real(IN)       :: idel(3),
!!                         real(OUT)      :: QVisc,
!!                         real, optional :: rCoord,
!!                         real, optional :: mu)
!!
!!
!!  DESCRIPTION 
!!
!!     This routine calculates viscous heating
!!
!! ARGUMENTS
!! 
!!   nvars           : number of velocity variables
!!   solnVec         : UNK array
!!   i,j,k           : cell indices
!!   idel            : 1./del
!!   QVisc           : viscoud heating
!!   rCoord          : radial coordinate for cylindrical
!!   mu              : dynamic viscosity
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES
!!
!!***

subroutine  Diffuse_getQVisc(nvars,solnVec,i,j,k,idel,QVisc,rCoord,mu)
  
  use Diffuse_data,     ONLY:  diff_geometry
  ! use diff_saData, ONLY: diff_visc
  
#include "Flash.h"
#include "constants.h"

  implicit none
  
  integer, intent(IN):: nvars
  real, pointer, dimension(:,:,:,:) :: solnVec
  integer, intent(IN):: i, j, k
  real, intent(IN) :: idel(MDIM)
  real, intent(OUT) :: QVisc
  real, optional :: rCoord
  real, optional :: mu

  integer :: var, dim
  real, dimension(3,3) :: gradv, tau, cylgradv
  real :: div
#ifdef COND_VAR
  integer, parameter :: viscvar=COND_VAR  
#else
  integer, parameter :: viscvar=0
#endif
  real :: muLoc
  real, allocatable :: velVec(:,:,:,:)

  QVisc = 0.
#ifndef VELX_VAR
  return
#else
#ifdef BDRY_VAR
  if (solnVec(BDRY_VAR,i,j,k) > 0.) return
#endif

  if (present(mu)) then
     muLoc = mu
  else
     muLoc = solnVec(viscvar,i,j,k)
  endif

  gradv = 0.
  tau = 0.
  cylgradv = 0.

  allocate(velVec(nvars,-1:1,-K2D:K2D,-K3D:K3D))
#ifdef VELX_VAR
  velVec = solnvec(VELX_VAR:VELZ_VAR,i-1:i+1,j-K2D:j+K2D,k-K3D:k+K3D)
#else
  velVec = solnvec(diff_visc%iVar,i-1:i+1,j-K2D:j+K2D,k-K3D:k+K3D)
#endif

  !! this effectively enforces a reflecting BC at BDRY interfaces
#ifdef BDRY_VAR
  do var=1, nvars
     where (solnVec(BDRY_VAR,i-1:i+1,j-K2D:j+K2D,k-K3D:k+K3D) > 0.)
        velVec(var,:,:,:) = -velVec(var,0,0,0)
     end where
  end do
#endif

  do var=1,nvars
     gradv(var,1) = (velVec(var,1,0,0) - velVec(var,-1,0,0))*idel(1)*0.5
#if NDIM  >= 2
     gradv(var,2) = (velVec(var,0,1,0) - velVec(var,0,-1,0))*idel(2)*0.5
#if NDIM == 3
     gradv(var,3) = (velVec(var,0,0,1) - velVec(var,0,0,-1))*idel(3)*0.5
#endif
#endif
  end do
  deallocate(velVec)

  div=sum((/(gradv(dim,dim),dim=1,NDIM)/))

  if (diff_geometry == CYLINDRICAL) then
     div = div + solnVec(VELX_VAR,i,j,k) / rCoord

     !! switch 2 and 3 indices
     cylgradv(1,1) = gradv(1,1)
     cylgradv(2,1) = gradv(3,1)
     cylgradv(3,1) = gradv(2,1)
     cylgradv(1,3) = gradv(1,2)
     cylgradv(2,3) = gradv(3,2)
     cylgradv(3,3) = gradv(2,2)
     cylgradv(1,2) = -solnVec(VELZ_VAR,i,j,k) / rCoord
     cylgradv(2,2) =  solnVec(VELX_VAR,i,j,k) / rCoord
     gradv = cylgradv
  end if


  tau=gradv+transpose(gradv)
  do dim=1,3
     tau(dim,dim)=tau(dim,dim)-2.0/3.0*div
  end do

  QVisc=muLoc*sum(tau*gradv)

  return
#endif
  
end subroutine Diffuse_getQVisc
