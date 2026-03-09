!!****if* source/Simulation/SimulationMain/unitTest/Laser_RingOn3DCylCan/RadAcc/sim_printResults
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
!!   This routine prints some general info about the simulation.
!!   Only the master processor does the printout.
!!
!!***

subroutine sim_printResults ()

  use Simulation_data,    ONLY : sim_baseName,             &
                                 sim_globalMe,             &
                                 sim_minRelRadius,         &
                                 sim_maxRelRadius,         &
                                 sim_minRelSpeed,          &
                                 sim_maxRelSpeed,          &
                                 sim_minRelPower,          &
                                 sim_maxRelPower,          &
                                 sim_maxRingTicOccupation, &
                                 sim_minRingTicOccupation, &
                                 sim_nc,                   &
                                 sim_numRaysLaunched,      &
                                 sim_numRaysExitedDomain,  &
                                 sim_nw,                   &
                                 sim_refinementLevel,      &
                                 sim_sumRingTicOccupation, &
                                 sim_Tw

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
  write (fileUnit,'(a)') "      LASER RING ON 3D CYLINDRICAL CAN SIMULATION PRINTOUT"
  write (fileUnit,'(/)')
!
!
!     ...Print out the general info.
!
!
  write (fileUnit,'(1x,a,es20.10)') "            Electron density at tube center (#/cm^3) = ",sim_nw
  write (fileUnit,'(1x,a,es20.10)') "                  Critical electron density (#/cm^3) = ",sim_nc
  write (fileUnit,'(1x,a,es20.10)') "             Electron temperature at tube center (K) = ",sim_Tw
  write (fileUnit,'(1x,a,i2)'     ) "                         Simulation refinement level = ",sim_refinementLevel
!
!
!   ...Print out the results title. 
!
!
  write (fileUnit,'(/)')
  write (fileUnit,'(a)') "                     RESULTS"
  write (fileUnit,'(/)')
!
!
!     ...Print out the results.
!
!
  write (fileUnit,'(1x,a,es20.10)') "          Minimum relative radius    = ",sim_minRelRadius
  write (fileUnit,'(1x,a,es20.10)') "          Maximum relative radius    = ",sim_maxRelRadius
  write (fileUnit,'(1x,a,es20.10)') "          Minimum relative speed     = ",sim_minRelSpeed
  write (fileUnit,'(1x,a,es20.10)') "          Maximum relative speed     = ",sim_maxRelSpeed
  write (fileUnit,'(1x,a,es20.10)') "          Minimum relative power     = ",sim_minRelPower
  write (fileUnit,'(1x,a,es20.10)') "          Maximum relative power     = ",sim_maxRelPower
  write (fileUnit,'(1x,a,i2)')      "          Minimum ring tic occupancy = ",sim_minRingTicOccupation
  write (fileUnit,'(1x,a,i2)')      "          Maximum ring tic occupancy = ",sim_maxRingTicOccupation
  write (fileUnit,'(1x,a,i10)')     "              Sum ring tic occupancy = ",sim_sumRingTicOccupation
  write (fileUnit,'(1x,a,i10)')     "             Number of Rays Launched = ",sim_numRaysLaunched
  write (fileUnit,'(1x,a,i10)')     "        Number of Rays Exited Domain = ",sim_numRaysExitedDomain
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
