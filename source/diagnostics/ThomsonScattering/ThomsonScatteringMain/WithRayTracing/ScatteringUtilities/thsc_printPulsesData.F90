!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ScatteringUtilities/thsc_printPulsesData
!!
!! NAME
!!
!!  thsc_printPulsesData
!!
!! SYNOPSIS
!!
!!  call thsc_printPulsesData ()
!!
!! DESCRIPTION
!!
!!  Utility routine, which prints detailed info regarding the generated data
!!  for all pulses to a text file. The information is written out to a file named
!!  <basenm>ThscLaserPulsesPrint.txt, where <basenm> is the runtime parameter for
!!  output file names.
!!
!!***

subroutine thsc_printPulsesData ()

  use ThomsonScattering_data,  ONLY : thsc_baseName,              &
                                      thsc_globalMe,              &
                                      thsc_numberOfPulses,        &
                                      thsc_pulseNumberOfSections, &
                                      thsc_pulses

  implicit none
   
#include "Flash.h"
#include "constants.h"

  character (len = MAX_STRING_LENGTH) :: fileName

  integer :: fileUnit
  integer :: numberOfSections
  integer :: pulse
  integer :: section
  integer :: ut_getFreeFileUnit

  real    :: pulsePower
  real    :: pulseTime
!
!
!   ...Do the printout only on the master processor.
!
!
  if (thsc_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Open the printout file.
!
!
  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (thsc_baseName) // "ThscLaserPulsesPrint.txt"

  open (fileUnit, file = fileName)
!
!
!     ...Loop over all pulses.
!
!
  do pulse = 1, thsc_numberOfPulses

     write (fileUnit,'(/)'   )
     write (fileUnit,'(a,i2)') "              LASER PULSE NR ",pulse
     write (fileUnit,'(/)'   )
     write (fileUnit,'(a)'   ) "         Time            Power (erg/s)"
     write (fileUnit,'(a)'   ) " ----------------------------------------"

     numberOfSections = thsc_pulseNumberOfSections (pulse)

     do section = 1, numberOfSections

        pulseTime  = thsc_pulses (section, pulse) % pulseTime
        pulsePower = thsc_pulses (section, pulse) % pulsePower

        write (fileUnit,'(2es20.12)') pulseTime , pulsePower

     end do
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
end subroutine thsc_printPulsesData
