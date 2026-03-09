!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonSource/pem_setupEmissionBoxes
!!
!! NAME
!!
!!  pem_setupEmissionBoxes
!!
!! SYNOPSIS
!!
!!  call pem_setupEmissionBoxes ()
!!
!! DESCRIPTION
!!
!!  Sets up the emission boxes. These are defined through their bounding box coordinates (lower
!!  and upper corners). A check is done on each emission box to see if it has a positive volume.
!!  In case the user has not defined any emission box, the routine does nothing and exits right
!!  away.
!!
!! ARGUMENTS
!!
!!  none
!!
!! NOTES
!!
!!  The emission boxes need not be entirely inside the domain. They can also overlap in volume,
!!  i.e. an active emission region can be defined by more than one emission box.
!!
!!***

subroutine pem_setupEmissionBoxes ()

  use Driver_interface,            ONLY : Driver_abortFlash
  
  use ProtonEmission_data,         ONLY : pem_emissionBoxes,        &
                                          pem_numberOfEmissionBoxes

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none

#include "ProtonEmission.h"
#include "Flash.h"
#include "constants.h"

  character (len = MAX_STRING_LENGTH) :: parameterString

  integer :: emissionBox

  real    :: cornerLX, cornerLY, cornerLZ
  real    :: cornerUX, cornerUY, cornerUZ
!
!
!     ...Immediate return, if no emission boxes specified.
!
!  
  if (pem_numberOfEmissionBoxes < 1) then
      return
  end if
!
!
!     ...Allocate the emission boxes array.
!
!  
  allocate (pem_emissionBoxes (1:pem_numberOfEmissionBoxes))
!
!
!     ...Read the emission box runtime parameters.
!
!
  do emissionBox = 1, pem_numberOfEmissionBoxes

     write (parameterString,'(a,i0)') "pem_emissionBoxCornerLX_", emissionBox
     call RuntimeParameters_get (parameterString, cornerLX)

     write (parameterString,'(a,i0)') "pem_emissionBoxCornerLY_", emissionBox
     call RuntimeParameters_get (parameterString, cornerLY)

     write (parameterString,'(a,i0)') "pem_emissionBoxCornerLZ_", emissionBox
     call RuntimeParameters_get (parameterString, cornerLZ)

     write (parameterString,'(a,i0)') "pem_emissionBoxCornerUX_", emissionBox
     call RuntimeParameters_get (parameterString, cornerUX)

     write (parameterString,'(a,i0)') "pem_emissionBoxCornerUY_", emissionBox
     call RuntimeParameters_get (parameterString, cornerUY)

     write (parameterString,'(a,i0)') "pem_emissionBoxCornerUZ_", emissionBox
     call RuntimeParameters_get (parameterString, cornerUZ)
!
!
!     ...Catch any bad emission box.
!
!  
     if (cornerLX >= cornerUX) then
         write (*,*) ' Emission Box # , lower X, upper X = ',emissionBox, cornerLX, cornerUX
         call Driver_abortFlash ("pem_setupEmissionBoxes: The emission box volume is =< 0!")
     end if

     if (cornerLY >= cornerUY) then
         write (*,*) ' Emission Box # , lower Y, upper Y = ',emissionBox, cornerLY, cornerUY
         call Driver_abortFlash ("pem_setupEmissionBoxes: The emission box volume is =< 0!")
     end if

     if (cornerLZ >= cornerUZ) then
         write (*,*) ' Emission Box # , lower Z, upper Z = ',emissionBox, cornerLZ, cornerUZ
         call Driver_abortFlash ("pem_setupEmissionBoxes: The emission box volume is =< 0!")
     end if
!
!
!     ...Store emission box data into appropriate places.
!
!  
     pem_emissionBoxes (emissionBox) % cornerLX = cornerLX     ! in cm
     pem_emissionBoxes (emissionBox) % cornerLY = cornerLY     ! in cm
     pem_emissionBoxes (emissionBox) % cornerLZ = cornerLZ     ! in cm
     pem_emissionBoxes (emissionBox) % cornerUX = cornerUX     ! in cm
     pem_emissionBoxes (emissionBox) % cornerUY = cornerUY     ! in cm
     pem_emissionBoxes (emissionBox) % cornerUZ = cornerUZ     ! in cm

  enddo
!
!
!     ...Ready!
!
!
  return
end subroutine pem_setupEmissionBoxes
