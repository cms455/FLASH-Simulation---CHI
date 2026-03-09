!!****if* source/Simulation/SimulationMain/unitTest/ThomsonScattering/WithRayTracing/sim_doAnalysis
!!
!!  NAME 
!!
!!   sim_doAnalysis
!!
!!  SYNOPSIS
!!
!!   sim_doAnalysis (logical (out) :: perfect)
!!
!!  DESCRIPTION
!!
!!   This routine performs the analysis on the Thomson scattering unit test.
!!
!! ARGUMENTS
!!
!!  perfect : the success indicator for the simulation
!!
!!***

subroutine sim_doAnalysis (perfect)

  use ThomsonScattering_data,      ONLY : thsc_totalScatteredPower

  use Simulation_data,             ONLY : sim_globalComm,      &
                                          sim_globalMe,        &
                                          sim_tempTSMelectrons

  use Driver_interface,            ONLY : Driver_abortFlash

#include "Flash_mpi_implicitNone.fh"

#include "ThomsonScattering.h"
#include "Flash.h"
#include "constants.h"

  logical, intent (out) :: perfect

  integer  :: error
!
!
!        The 'perfect' indicator will be set initially to true as a default on all
!        processors. Only the master processor performs the testing and has thus the
!        possibility to change its status to false. The logical status of this indicator
!        will be broadcast from the master to all processors after the analysis has been
!        performed.
!
!        As the unit test has been designed, such that the maximum total scattered
!        power (for fully ionized Aluminium -> Al+13 nucleus + 13 electrons) is
!        1.e-7 * the laser power (1.e+16 erg/s) = 1.e+9 erg/s, we check against the
!        temperature of the Thomson scattering material (Aluminium) present in the
!        interaction region cell (1 cell only of dimensions 1x1x1 cm^3). The higher
!        the temperature, the closer the total scattered power is to the maximum
!        value. For lower temperatures, the aluminium will not be fully ionized and
!        hence less electrons contribute to the scattering.
!
!        For success, we require that:
!
!         Between 100 eV - 1000 eV  ->  scattered power between 0.90e+9 and 1.0e+9
!         Between  10 eV -  100 eV  ->  scattered power between 0.85e+9 and 1.0e+9
!
!        The unit test has been set up, such that the Aluminium electron and ion
!        temperatures are the same.
!
  perfect = .true.

  if (sim_globalMe == MASTER_PE) then

      perfect = thsc_totalScatteredPower <= 1.e+9

      if (sim_tempTSMelectrons >= 1.e+1 .and. sim_tempTSMelectrons <= 1.e+2) then
          perfect = perfect .and. thsc_totalScatteredPower >= 0.85e+9
      end if

      if (sim_tempTSMelectrons >= 1.e+2 .and. sim_tempTSMelectrons <= 1.e+3) then
          perfect = perfect .and. thsc_totalScatteredPower >= 0.9e+9
      end if

  end if
!
!
!     ...Broadcast the 'perfect' indicator.
!
!
  call MPI_Bcast (perfect,        &
                  1,              &
                  MPI_LOGICAL,    &
                  MASTER_PE,      &
                  sim_globalComm, &
                  error           )
!
!
!     ...Ready!
!
!
  return
end subroutine sim_doAnalysis
