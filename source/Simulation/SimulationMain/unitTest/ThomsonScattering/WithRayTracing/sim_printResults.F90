!!****if* source/Simulation/SimulationMain/unitTest/ThomsonScattering/WithRayTracing/sim_printResults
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
!!   This routine prints results of the Thomson scattering unit test. Only the master processor
!!   can make the printout.
!!
!!***

subroutine sim_printResults ()

  use Simulation_data, ONLY : sim_baseName, &
                              sim_globalMe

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
!  fileUnit = ut_getFreeFileUnit ()
!  fileName = trim (sim_baseName) // "Results.dat"
!
!  open (fileUnit, file = fileName)
!
!
!   ...Close the printout file.
!
!
!  close (fileUnit)
!
!
!     ...Ready!
!
!
  return
end subroutine sim_printResults
