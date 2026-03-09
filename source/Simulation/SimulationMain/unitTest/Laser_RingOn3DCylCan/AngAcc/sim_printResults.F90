!!****if* source/Simulation/SimulationMain/unitTest/Laser_RingOn3DCylCan/AngAcc/sim_printResults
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

  use Simulation_data,    ONLY : sim_baseName,           &
                                 sim_globalMe,           &
                                 sim_minRelSpeed,        &
                                 sim_maxRelSpeed,        &
                                 sim_minRayPower,        &
                                 sim_maxRayPower,        &
                                 sim_nc,                 &
                                 sim_nw,                 &
                                 sim_refinementLevel,    &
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
  write (fileUnit,'(1x,a,es20.10)') "                          Minimum relative ray speed = ",sim_minRelSpeed
  write (fileUnit,'(1x,a,es20.10)') "                          Maximum relative ray speed = ",sim_maxRelSpeed
  write (fileUnit,'(1x,a,es20.10)') "                          Minimum          ray power = ",sim_minRayPower
  write (fileUnit,'(1x,a,es20.10)') "                          Maximum          ray power = ",sim_maxRayPower
!
!
!     ...Print out the results.
!
!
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
