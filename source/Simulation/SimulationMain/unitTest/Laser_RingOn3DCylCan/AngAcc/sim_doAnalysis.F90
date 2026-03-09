!!****if* source/Simulation/SimulationMain/unitTest/Laser_RingOn3DCylCan/AngAcc/sim_doAnalysis
!!
!! NAME 
!!
!!  sim_doAnalysis
!!
!! SYNOPSIS
!!
!!  sim_doAnalysis (logical (out) :: perfect)
!!
!! DESCRIPTION
!!
!!  This routine analyzes the ray exit results.
!!
!! ARGUMENTS
!!
!!  perfect : the success indicator for the simulation
!!
!!***

subroutine sim_doAnalysis (perfect)

  use Simulation_Data,         ONLY : sim_globalComm,           &
                                      sim_globalMe,             &
                                      sim_minRelSpeed,          &
                                      sim_maxRelSpeed,          &
                                      sim_minRayPower,          &
                                      sim_maxRayPower,          &
                                      sim_minRelSpeedErrorBar,  &
                                      sim_maxRelSpeedErrorBar,  &
                                      sim_minRayPowerErrorBar,  &
                                      sim_maxRayPowerErrorBar,  &
                                      sim_refinementLevel

  use EnergyDeposition_Data,   ONLY : ed_beams,              &
                                      ed_numberOfBeams,      &
                                      ed_numberOfSavedRays,  &
                                      ed_raysSaved,          &
                                      ed_speedOfLight
                                      
  use Driver_interface,        ONLY : Driver_abortFlash

#include "Flash_mpi_implicitNone.fh"

#include "Flash.h"
#include "constants.h"

  logical, intent (out) :: perfect

  integer  :: error
  integer  :: ray, rayTag, raysLaunched, raysSaved

  real     :: cSqrInv
  real     :: maxRayPower, maxRelSpeed
  real     :: minRayPower, minRelSpeed
  real     :: rayPower
  real     :: rayR, rayP, rayZ
  real     :: speedSqr, relSpeedSqr
  real     :: velR, velP, velZ

  real     :: recvarray (1:2)
  real     :: sendarray (1:2)
!
!
!     ...Calculate the maximum square radial deviation and the maximum absolute partition
!        normalized power deviation for the current processor.
!
!
  perfect = .true.

  minRelSpeed = 10.0
  maxRelSpeed = 0.0
  minRayPower = 10.0
  maxRayPower = 0.0

  if (ed_numberOfSavedRays > 0) then

      cSqrInv = 1.0 / (ed_speedOfLight * ed_speedOfLight)

      do ray = 1,ed_numberOfSavedRays

         rayR     = ed_raysSaved (ray) % rayX
         rayP     = ed_raysSaved (ray) % rayY
         rayZ     = ed_raysSaved (ray) % rayZ
         velR     = ed_raysSaved (ray) % velX
         velP     = ed_raysSaved (ray) % velY
         velZ     = ed_raysSaved (ray) % velZ
         rayPower = ed_raysSaved (ray) % rayPower
         rayTag   = ed_raysSaved (ray) % rayTag

         speedSqr    = velR * velR + velP * velP + velZ * velZ
         relSpeedSqr = speedSqr * cSqrInv

         write (*,'(i8,6es20.12)') rayTag, rayR, rayP, rayZ, rayPower, sqrt (relSpeedSqr)

         minRelSpeed = min (relSpeedSqr, minRelSpeed)
         maxRelSpeed = max (relSpeedSqr, maxRelSpeed)
         minRayPower = min (rayPower,    minRayPower)
         maxRayPower = max (rayPower,    maxRayPower)

      end do

      minRelSpeed = sqrt (minRelSpeed)
      maxRelSpeed = sqrt (maxRelSpeed)
!
!
!     ...Check, if these four values are below the error bars.
!
!
      perfect =      (minRelSpeed >= sim_minRelSpeedErrorBar (sim_refinementLevel)) &
               .and. (maxRelSpeed <= sim_maxRelSpeedErrorBar (sim_refinementLevel)) &
               .and. (minRayPower >= sim_minRayPowerErrorBar (sim_refinementLevel)) &
               .and. (maxRayPower <= sim_maxRayPowerErrorBar (sim_refinementLevel))

  end if
!
!
!     ...Determine the overall minimum/maximum values between all the processors and
!        communicate these values to all processor.
!
!
  sendarray (1) = minRelSpeed
  sendarray (2) = minRayPower

  call MPI_Allreduce (sendarray,      &     ! the sending array on current processor P
                      recvarray,      &     ! the receiving array at the master
                      2,              &     ! number of sending elements on current processor P
                      FLASH_REAL,     &     ! of type real
                      MPI_Min,        &     ! kind of reduce operation
                      sim_globalComm, &     ! global communicator
                      error           )     ! error handle

  sim_minRelSpeed = recvarray (1)
  sim_minRayPower = recvarray (2)

  sendarray (1) = maxRelSpeed
  sendarray (2) = maxRayPower

  call MPI_Allreduce (sendarray,      &     ! the sending array on current processor P
                      recvarray,      &     ! the receiving array at the master
                      2,              &     ! number of sending elements on current processor P
                      FLASH_REAL,     &     ! of type real
                      MPI_Max,        &     ! kind of reduce operation
                      sim_globalComm, &     ! global communicator
                      error           )     ! error handle

  sim_maxRelSpeed = recvarray (1)
  sim_maxRayPower = recvarray (2)
!
!
!     ...Check, if number of saved rays is equal to the total number of rays launched
!        by the beam.
!
!
  call MPI_Allreduce (ed_numberOfSavedRays, &     ! the value on current processor P
                      raysSaved,            &     ! the sum on all processors
                      1,                    &     ! number of sending elements on current processor P
                      FLASH_INTEGER,        &     ! of type integer
                      MPI_Sum,              &     ! kind of reduce operation
                      sim_globalComm,       &     ! global communicator
                      error                 )     ! error handle

  if (sim_globalMe == MASTER_PE) then
      raysLaunched = ed_beams (1) % numberOfRays
      write (*,*) ' raysLaunched = ',raysLaunched
      write (*,*) ' raysSaved    = ',raysSaved
  end if
!
!
!     ...Ready!
!
!
  return
end subroutine sim_doAnalysis
