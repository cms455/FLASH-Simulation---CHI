!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/thsc_setupPulses
!!
!! NAME
!!
!!  thsc_setupPulses
!!
!! SYNOPSIS
!!
!!  call thsc_setupPulses ()
!!
!! DESCRIPTION
!!
!!  Sets up and characterizes the pulses to be used in the simulation.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!  All needed info is read in as runtime parameters.
!!
!!***

subroutine thsc_setupPulses ()

  use Driver_interface,            ONLY : Driver_abortFlash

  use ThomsonScattering_data,       ONLY : thsc_Joule2erg,             &
                                          thsc_numberOfPulses,        &
                                          thsc_pulseNumberOfSections, &
                                          thsc_pulses,                &
                                          thsc_pulsesAreSetup

  use Logfile_interface,           ONLY : Logfile_stampMessage

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none

#include "ThomsonScattering.h"
#include "Flash.h"
#include "constants.h"

  integer :: numberOfSections
  integer :: pulse
  integer :: section

  real    :: oldTime
  real    :: pulsePower
  real    :: pulseTime

  character (len = MAX_STRING_LENGTH) :: parameterString

  if (thsc_numberOfPulses < 1) then
      call Driver_abortFlash ("thsc_setupPulses: No pulse defined!")
  end if

  if (thsc_numberOfPulses > THSC_MAXPULSES) then
      call Logfile_stampMessage ("thsc_setupPulses: ERROR")
      call Logfile_stampMessage ("# of pulses > maximum # of pulse runtime parameters!")
      call Logfile_stampMessage ("Not enough pulse runtime parameters created.")
      call Logfile_stampMessage ("Increase the maximum number of pulse runtime parameters")
      call Logfile_stampMessage ("using the thsc_maxPulses=<number of pulses> setup option.")
      call Driver_abortFlash    ("thsc_setupPulses: Not enough pulse runtime parameters. See Log File!")
  end if
!
!
!     ...Allocate the pulses array(s) and read in the data.
!        Check for nonsense (negative time or power, nonincreasing times).
!
!  
  allocate (thsc_pulseNumberOfSections                        (1:thsc_numberOfPulses)) !SHOULD DEALLOCATE SOMEWHERE, BUT OK
  allocate (thsc_pulses                (1:THSC_MAXPULSESECTIONS, 1:thsc_numberOfPulses)) !SHOULD DEALLOCATE SOMEWHERE, BUT OK
  
  do pulse = 1, thsc_numberOfPulses

     write (parameterString,'(a,i0)') "thsc_numberOfSections_", pulse
     call RuntimeParameters_get (parameterString, numberOfSections)

     if (numberOfSections < 2) then
         call Driver_abortFlash ("thsc_setupPulses: No timeframe for current pulse!")
     end if

     if (numberOfSections > THSC_MAXPULSESECTIONS) then
         call Logfile_stampMessage ("thsc_setupPulses: ERROR")
         call Logfile_stampMessage ("There is not enough storage for the laser pulses sections.")
         call Logfile_stampMessage ("Increase the maximum number of pulses sections using the")
         call Logfile_stampMessage ("thsc_maxPulseSections=<number of sections> setup option")
         call Driver_abortFlash    ("thsc_setupPulses: Not enough storage for pulse sections! See Log File!")
     end if

     thsc_pulseNumberOfSections (pulse) = numberOfSections

     write (parameterString,'(a,i0,a,i0)') "thsc_time_", pulse, "_", 1
     call RuntimeParameters_get (parameterString, pulseTime)

     write (parameterString,'(a,i0,a,i0)') "thsc_power_", pulse, "_", 1
     call RuntimeParameters_get (parameterString, pulsePower)

     if (pulsePower < 0.0) then
         call Driver_abortFlash ("thsc_setupPulses: negative pulse power found!")
     end if

     thsc_pulses (1,pulse) % pulseTime  = pulseTime
     thsc_pulses (1,pulse) % pulsePower = pulsePower * thsc_Joule2erg             ! Watt (J/s) -> erg/s

     oldTime = pulseTime

     do section = 2, numberOfSections

        write (parameterString,'(a,i0,a,i0)') "thsc_time_", pulse, "_", section
        call RuntimeParameters_get (parameterString, pulseTime)
        
        write (parameterString,'(a,i0,a,i0)') "thsc_power_", pulse, "_", section
        call RuntimeParameters_get (parameterString, pulsePower)

        if (pulseTime <= oldTime) then
            call Driver_abortFlash ("thsc_setupPulses: Wrong time order for pulse sections!")
        end if

        if (pulsePower < 0.0) then
            call Driver_abortFlash ("thsc_setupPulses: Negative pulse power specified!")
        end if

        thsc_pulses (section, pulse) % pulseTime  = pulseTime
        thsc_pulses (section, pulse) % pulsePower = pulsePower * thsc_Joule2erg

        oldTime = pulseTime

     end do
        
  enddo
!
!
!     ...Set pulses status indicator.
!
!
  thsc_pulsesAreSetup = .true.
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_setupPulses
