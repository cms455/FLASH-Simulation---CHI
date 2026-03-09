!!****if* source/physics/sourceTerms/EnergyDeposition/EnergyDepositionMain/Laser/LaserUtilities/ed_confineRayAngles3Dcyl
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
!!  within the allowed range of [0 - 2pi]. If a ray has an angle phi >= 2pi,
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
!!        !! IMPORTANT !!
!!
!!  It seems to be crucial to confine angles such that 2pi is seen as a 0 angle.
!!  Hence the confine condition is >= 2pi rather than > 2pi (see below). If only > 2pi
!!  is used, it seems that the Grid particles unit will loose rays along the 2 pi angle.
!!
!!***

subroutine ed_confineRayAngles3Dcyl ()

  use EnergyDeposition_data, ONLY : ed_rayCount, &
                                    ed_rays

  implicit none

#include "constants.h"
#include "EnergyDeposition.h"

  integer :: ray
  real    :: twoPi
!
!
!     ...Loop over all current active rays and confine the angles.
!
!
  if (ed_rayCount > 0) then

      twoPi = PI + PI

      do ray = 1,ed_rayCount
         if (ed_rays (RAY_POSY,ray) < 0.0) then
             ed_rays (RAY_POSY,ray) = ed_rays (RAY_POSY,ray) + twoPi
         else if (ed_rays (RAY_POSY,ray) >= twoPi) then
             ed_rays (RAY_POSY,ray) = ed_rays (RAY_POSY,ray) - twoPi
         end if
      end do

  end if
!
!
!     ...Ready!
!
!
  return
end subroutine ed_confineRayAngles3Dcyl
