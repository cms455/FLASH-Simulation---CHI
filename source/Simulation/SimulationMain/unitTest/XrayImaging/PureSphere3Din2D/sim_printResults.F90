!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere3Din2D/sim_printResults
!!
!!  NAME 
!!
!!   sim_printResults
!!
!!  SYNOPSIS
!!
!!   sim_printResults ()
!!
!!  DESCRIPTION
!!
!!   This routine prints some general info about the simulation. Only the master processor
!!   does the printout.
!!
!!***

subroutine sim_printResults ()

  use Simulation_data,     ONLY : sim_baseName,          &
                                  sim_globalMe,          &
                                  sim_radiusInnersphere, &
                                  sim_radiusOutersphere
  implicit none

#include "Flash.h"
#include "constants.h"

  character (len = MAX_STRING_LENGTH) :: fileName

  integer  :: fileUnit
  integer  :: ut_getFreeFileUnit
!
!
!   ...Do the printout only on the master processor.
!
!
  if (sim_globalMe /= MASTER_PE) then
      return
  end if
!
!
!   ...Open the printout file.
!
!
  fileUnit = ut_getFreeFileUnit ()
  fileName = trim (sim_baseName) // "Results.dat"

  open (fileUnit, file = fileName)
!
!
!   ...Print out the main title. 
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "      XRAY IMAGING: SIMULATION PRINTOUT"
  write (fileUnit,'(/)')
!
!
!   ...Print out the results title. 
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "                     RESULTS"
  write (fileUnit,'(/)')

  write (fileUnit,'(a,es20.12)') " Minimum outer sphere radius = ",sim_radiusOutersphere
  write (fileUnit,'(a,es20.12)') " Maximum inner sphere radius = ",sim_radiusInnersphere
!
!
!   ...Close the printout file.
!
!
  close (fileUnit)
!
!
!     ...Ready!
!
!
  return
end subroutine sim_printResults
