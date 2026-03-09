!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonSource/pem_activeEmissionRegion
!!
!! NAME
!!
!!  pem_activeEmissionRegion
!!
!! SYNOPSIS
!!
!!  pem_activeEmissionRegion (real (in) :: x,
!!                            real (in) :: y,
!!                            real (in) :: z)
!!
!! DESCRIPTION
!!
!!  This logical function returns true, if the (x,y,z) triple lays within at least one
!!  of the emission boxes and within the calculation domain. If no emission boxes have
!!  been specified, the entire domain is assumed to emit protons.
!!
!! ARGUMENTS
!!
!!  x : emission location x-coordinate
!!  y : emission location y-coordinate
!!  z : emission location z-coordinate
!!
!! NOTES
!!        
!!  none
!!
!!***

logical function pem_activeEmissionRegion (x,y,z)

  use ProtonEmission_data,  ONLY : pem_domainXmax,            &
                                   pem_domainXmin,            &
                                   pem_domainYmax,            &
                                   pem_domainYmin,            &
                                   pem_domainZmax,            &
                                   pem_domainZmin,            &
                                   pem_emissionBoxes,         &
                                   pem_numberOfEmissionBoxes

  implicit none

  real, intent (in) :: x,y,z

  integer :: emissionBox

  real    :: cornerLX, cornerLY, cornerLZ
  real    :: cornerUX, cornerUY, cornerUZ
!
!
!     ...Check, if the region should emit protons.
!
!
  pem_activeEmissionRegion = .true.

  if (pem_numberOfEmissionBoxes > 0) then

      do emissionBox = 1, pem_numberOfEmissionBoxes

         cornerLX = pem_emissionBoxes (emissionBox) % cornerLX
         cornerLY = pem_emissionBoxes (emissionBox) % cornerLY
         cornerLZ = pem_emissionBoxes (emissionBox) % cornerLZ
         cornerUX = pem_emissionBoxes (emissionBox) % cornerUX
         cornerUY = pem_emissionBoxes (emissionBox) % cornerUY
         cornerUZ = pem_emissionBoxes (emissionBox) % cornerUZ

         pem_activeEmissionRegion =      (x >= cornerLX) &
                                   .and. (x <= cornerUX) &
                                   .and. (y >= cornerLY) &
                                   .and. (y <= cornerUY) &
                                   .and. (z >= cornerLZ) &
                                   .and. (z <= cornerUZ)

         if (pem_activeEmissionRegion) exit

      end do
  end if

  pem_activeEmissionRegion =  pem_activeEmissionRegion  &
                            .and. (x >= pem_domainXmin) &
                            .and. (x <= pem_domainXmax) &
                            .and. (y >= pem_domainYmin) &
                            .and. (y <= pem_domainYmax) &
                            .and. (z >= pem_domainZmin) &
                            .and. (z <= pem_domainZmax)
!
!
!     ...Ready!
!
!
  return
end function pem_activeEmissionRegion
