!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_printEmissionBoxesData
!!
!! NAME
!!
!!  pem_printEmissionBoxesData
!!
!! SYNOPSIS
!!
!!  call pem_printEmissionBoxesData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the emission boxes data.
!!  The information is written out to a file named <basenm>ProtonEmissionBoxes.txt,
!!  where <basenm> is the runtime parameter for output file names.
!!
!!***

subroutine pem_printEmissionBoxesData ()

  use Driver_interface,     ONLY : Driver_abortFlash

  use ProtonEmission_data,  ONLY : pem_baseName,              &
                                   pem_domainXmax,            &
                                   pem_domainXmin,            &
                                   pem_domainYmax,            &
                                   pem_domainYmin,            &
                                   pem_domainZmax,            &
                                   pem_domainZmin,            &
                                   pem_emissionBoxes,         &
                                   pem_globalMe,              &
                                   pem_numberOfEmissionBoxes

  implicit none
   
#include "constants.h"
#include "ProtonEmission.h"
#include "Flash.h"

  character (len =  MAX_STRING_LENGTH) :: fileName

  logical :: insideDomainX, insideDomainY, insideDomainZ

  integer :: emissionBox
  integer :: fileUnit
  integer :: ut_getFreeFileUnit

  real    :: cornerLX, cornerLY, cornerLZ
  real    :: cornerUX, cornerUY, cornerUZ
!
!
!   ...Do the printout only on the master processor.
!
!
  if (pem_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Open the printout file.
!
!
  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (pem_baseName) // "ProtonEmissionBoxes.txt"

  open (fileUnit, file = fileName)
!
!
!     ...Loop over all emission boxes.
!
!
  write (fileUnit,'(/)'        )
  write (fileUnit,'(a,i2)'     ) " TOTAL NUMBER OF PROTON EMISSION BOXES = ", pem_numberOfEmissionBoxes
  write (fileUnit,'(/)'        )

  do emissionBox = 1, pem_numberOfEmissionBoxes

     cornerLX = pem_emissionBoxes (emissionBox) % cornerLX
     cornerLY = pem_emissionBoxes (emissionBox) % cornerLY
     cornerLZ = pem_emissionBoxes (emissionBox) % cornerLZ
     cornerUX = pem_emissionBoxes (emissionBox) % cornerUX
     cornerUY = pem_emissionBoxes (emissionBox) % cornerUY
     cornerUZ = pem_emissionBoxes (emissionBox) % cornerUZ

     insideDomainX = (cornerLX >= pem_domainXmin) .and. (cornerUX <= pem_domainXmax)
     insideDomainY = (cornerLY >= pem_domainYmin) .and. (cornerUY <= pem_domainYmax)
     insideDomainZ = (cornerLZ >= pem_domainZmin) .and. (cornerUZ <= pem_domainZmax)

     write (fileUnit,'(/)'        )
     write (fileUnit,'(a,i2)'     ) "             PROTON EMISSION BOX NR ", emissionBox
     write (fileUnit,'(/)'        )

     write (fileUnit,'(a,es20.12)') " Bounding box lower x-coordinate      = ", cornerLX
     write (fileUnit,'(a,es20.12)') " Bounding box lower y-coordinate      = ", cornerLY
     write (fileUnit,'(a,es20.12)') " Bounding box lower z-coordinate      = ", cornerLZ
     write (fileUnit,'(a,es20.12)') " Bounding box upper x-coordinate      = ", cornerUX
     write (fileUnit,'(a,es20.12)') " Bounding box upper y-coordinate      = ", cornerUY
     write (fileUnit,'(a,es20.12)') " Bounding box upper z-coordinate      = ", cornerUZ
     write (fileUnit,'(a,L1)'     ) " Emission box inside x-part of domain = ", insideDomainX
     write (fileUnit,'(a,L1)'     ) " Emission box inside y-part of domain = ", insideDomainY
     write (fileUnit,'(a,L1)'     ) " Emission box inside z-part of domain = ", insideDomainZ

  end do
!
!
!   ...Close the printout file.
!
!
  close (fileUnit)
!
!
!    ...Ready!
!
!  
  return
end subroutine pem_printEmissionBoxesData
