!!****if* source/physics/Diffuse/Diffuse_getQVisc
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
!!                         real, optional :: rCoord)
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
!!
!! SIDE EFFECTS
!!
!!  
!! NOTES
!!
!!***

subroutine  Diffuse_getQVisc(nvars,solnVec,i,j,k,idel,QVisc,rCoord,mu)
  
  implicit none
  
  integer, intent(IN):: nvars
  real, pointer, dimension(:,:,:,:) :: solnVec
  integer, intent(IN):: i, j, k
  real, intent(IN) :: idel(3)
  real, intent(OUT) :: QVisc
  real, optional :: rCoord
  real, optional :: mu

  !! Stub
  return
  
end subroutine Diffuse_getQVisc
