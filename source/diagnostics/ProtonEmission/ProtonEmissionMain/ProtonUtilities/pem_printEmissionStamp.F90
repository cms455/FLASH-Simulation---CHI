!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_printEmissionStamp
!!
!! NAME
!!
!!  pem_printEmissionStamp
!!
!! SYNOPSIS
!!
!!  call pem_printEmissionStamp (real, intent (in) :: timeStep,
!!                               real, intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Prints out the current emission statistics of the proton emission unit:
!!
!!        i) total number of protons emitted so far
!!       ii) number of protons emitted during the current timestep
!!
!! ARGUMENTS
!!
!!  timeStep       : Current time step value
!!  timeSimulation : Current simulation time
!!
!! NOTES
!!
!!  Only the master processor writes to the emission profile file.
!!
!!***

subroutine pem_printEmissionStamp (timeStep, timeSimulation)

  use ProtonEmission_data,  ONLY : pem_currentStepNumber,        &
                                   pem_detectors,                &
                                   pem_emissionProfileFileUnit,  &
                                   pem_emissionProtonCount,      &
                                   pem_globalMe,                 &
                                   pem_numberOfDetectors,        &
                                   pem_totalCountProtonsEmitted

  implicit none
   
#include "Flash.h"
#include "constants.h"

  real, intent (in) :: timeStep
  real, intent (in) :: timeSimulation

  integer :: detector
  integer :: fileUnit
!
!
!   ...Do the emission stamp printout only on the master processor.
!
!
  if (pem_globalMe /= MASTER_PE) then
      return
  end if
!
!
!     ...Print the emission stamp.
!
!
  fileUnit = pem_emissionProfileFileUnit

  write (fileUnit,'(i5,1x,2es12.4,i12,2es20.10,i7)') pem_currentStepNumber,           &
                                                     timeSimulation,                  &
                                                     timeStep,                        &
                                                     pem_emissionProtonCount,         &
                                                     pem_totalCountProtonsEmitted,    &
                                                     pem_detectors (1) % protonCount, &
                                                     1

  if (pem_numberOfDetectors > 1) then

      do detector = 2, pem_numberOfDetectors
         write (fileUnit,'(62x,es20.10,i7)') pem_detectors (detector) % protonCount, detector
      end do

  end if
!
!
!    ...Ready!
!
!  
  return
end subroutine pem_printEmissionStamp
