!!****if* source/physics/sourceTerms/EnergyDeposition/localAPI/ed_confineRayAngles3Dcyl
!!
!! NAME
!!
!!  ed_confineRayAngles3Dcyl
!!
!! SYNOPSIS
!!
!!  call ed_confineRayAngles3Dcyl ()
!!
!! DESCRIPTION
!!
!!  This routine confines the ray angles in 3D cylindrical coordinates to
!!  within the allowed range of [0 - 2pi]. If a ray has an angle phi > 2pi,
!!  it is reset to phi = phi - 2pi. Likewise, if a ray has an angle phi < 0,
!!  it is reset to phi = phi + 2pi.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!  All processors call this routine and confine the ray angles on their local
!!  set of rays.
!!
!!***

subroutine ed_confineRayAngles3Dcyl ()

  implicit none

  return
end subroutine ed_confineRayAngles3Dcyl
