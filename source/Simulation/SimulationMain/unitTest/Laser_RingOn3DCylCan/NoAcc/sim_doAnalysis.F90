!!****if* source/Simulation/SimulationMain/unitTest/Laser_RingOn3DCylCan/NoAcc/sim_doAnalysis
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
                                      sim_minRelRadius,         &
                                      sim_maxRelRadius,         &
                                      sim_minRelSpeed,          &
                                      sim_maxRelSpeed,          &
                                      sim_minRelPower,          &
                                      sim_maxRelPower,          &
                                      sim_minRelRadiusErrorBar, &
                                      sim_maxRelRadiusErrorBar, &
                                      sim_minRelSpeedErrorBar,  &
                                      sim_maxRelSpeedErrorBar,  &
                                      sim_minRelPowerErrorBar,  &
                                      sim_maxRelPowerErrorBar,  &
                                      sim_maxRingTicOccupation, &
                                      sim_minRingTicOccupation, &
                                      sim_numRaysLaunched,      &
                                      sim_numRaysExitedDomain,  &
                                      sim_refinementLevel,      &
                                      sim_sumRingTicOccupation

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

  integer  :: angularTic
  integer  :: error
  integer  :: ray, rayTag

  integer, allocatable :: ringTics (:)

  real     :: angularTicSize
  real     :: cInv
  real     :: maxRelRadius, maxRelPower, maxRelSpeed
  real     :: minRelRadius, minRelPower, minRelSpeed
  real     :: phi
  real     :: r,x,y
  real     :: rayR, rayP, rayZ, rayPower
  real     :: relRadius, relSpeed, relPower
  real     :: velR, velP, velZ

  real     :: recvarray (1:3)
  real     :: sendarray (1:3)
!
!
!     ...Calculate the minimum/maximum relative deviation of the radial, speed
!        and power of all rays for the current processor.
!
!
  perfect = .true.

  sim_numRaysLaunched = ed_beams (1) % numberOfRays
  angularTicSize      = real (sim_numRaysLaunched) / (2 * PI)

  allocate (ringTics (0:sim_numRaysLaunched-1))
  ringTics (:) = 0

  minRelRadius = 2.0
  maxRelRadius = 0.0
  minRelSpeed  = 2.0
  maxRelSpeed  = 0.0
  minRelPower  = 2.0
  maxRelPower  = 0.0

  if (ed_numberOfSavedRays > 0) then

      cInv = 1.0 / ed_speedOfLight

      do ray = 1,ed_numberOfSavedRays

         rayR     = ed_raysSaved (ray) % rayX
         rayP     = ed_raysSaved (ray) % rayY
         rayZ     = ed_raysSaved (ray) % rayZ
         velR     = ed_raysSaved (ray) % velX
         velP     = ed_raysSaved (ray) % velY
         velZ     = ed_raysSaved (ray) % velZ
         rayPower = ed_raysSaved (ray) % rayPower
         rayTag   = ed_raysSaved (ray) % rayTag

         x         = rayR * cos (rayP)
         y         = rayR * sin (rayP)
         r         = sqrt (x * x + rayZ * rayZ)
         phi       = asin (rayZ / r)            ! in range [-pi/2 to +pi/2]

         if (x <= 0.0) then                     !
             phi = PI - phi                     !
         else if (rayZ < 0.0) then              ! make sure phi is in range [0 - 2pi]
             phi = 2 * PI + phi                 !
         end if                                 !

         angularTic = nint (angularTicSize * phi)
         relRadius  = r * 2
         relSpeed   = sqrt (velR * velR + velP * velP + velZ * velZ) * cInv
         relPower   = rayPower * (2.0 ** y)

!         write (*,'(i8,6es20.12)') rayTag, rayR, rayP, rayZ, relRadius, relSpeed, relPower

         minRelRadius = min (relRadius, minRelRadius)
         maxRelRadius = max (relRadius, maxRelRadius)
         minRelSpeed  = min (relSpeed,  minRelSpeed )
         maxRelSpeed  = max (relSpeed,  maxRelSpeed )
         minRelPower  = min (relPower,  minRelPower )
         maxRelPower  = max (relPower,  maxRelPower )

         ringTics (angularTic) = ringTics (angularTic) + 1

      end do
!
!
!     ...Check, if these six values are below the error bars.
!
!
      perfect =      (minRelRadius >= sim_minRelRadiusErrorBar) &
               .and. (maxRelRadius <= sim_maxRelRadiusErrorBar) &
               .and. (minRelSpeed  >= sim_minRelSpeedErrorBar ) &
               .and. (maxRelSpeed  <= sim_maxRelSpeedErrorBar ) &
               .and. (minRelPower  >= sim_minRelPowerErrorBar ) &
               .and. (maxRelPower  <= sim_maxRelPowerErrorBar )

  end if
!
!
!     ...Determine the overall minimum/maximum values between all the processors and
!        communicate these values to all processor.
!
!
  sendarray (1) = minRelRadius
  sendarray (2) = minRelSpeed
  sendarray (3) = minRelPower

  call MPI_Allreduce (sendarray,      &     ! the sending array on current processor P
                      recvarray,      &     ! the receiving array at the master
                      3,              &     ! number of sending elements on current processor P
                      FLASH_REAL,     &     ! of type real
                      MPI_Min,        &     ! kind of reduce operation
                      sim_globalComm, &     ! global communicator
                      error           )     ! error handle

  sim_minRelRadius = recvarray (1)
  sim_minRelSpeed  = recvarray (2)
  sim_minRelPower  = recvarray (3)

  sendarray (1) = maxRelRadius
  sendarray (2) = maxRelSpeed
  sendarray (3) = maxRelPower

  call MPI_Allreduce (sendarray,      &     ! the sending array on current processor P
                      recvarray,      &     ! the receiving array at the master
                      3,              &     ! number of sending elements on current processor P
                      FLASH_REAL,     &     ! of type real
                      MPI_Max,        &     ! kind of reduce operation
                      sim_globalComm, &     ! global communicator
                      error           )     ! error handle

  sim_maxRelRadius = recvarray (1)
  sim_maxRelSpeed  = recvarray (2)
  sim_maxRelPower  = recvarray (3)
!
!
!     ...Check, if total number of saved rays is equal to the total number of rays launched
!        by the beam.
!
!
  call MPI_Allreduce (ed_numberOfSavedRays,    &     ! the value on current processor P
                      sim_numRaysExitedDomain, &     ! the sum on all processors
                      1,                       &     ! number of sending elements on current processor P
                      FLASH_INTEGER,           &     ! of type integer
                      MPI_Sum,                 &     ! kind of reduce operation
                      sim_globalComm,          &     ! global communicator
                      error                    )     ! error handle

  perfect = perfect .and. (sim_numRaysExitedDomain == sim_numRaysLaunched)
!
!
!     ...Check, if the laser ring retained its shape. In an ideal case all
!        ring tics are occupied only once. Due to the heavy burden of keeping a
!        straight path in 3D cylindrical coordinates, we allow for a small ring
!        distortion, in which some tics will be occupied twice at most (and
!        correspondingly some will not be occupied at all). The sum of tic
!        occupancies must be equal to the number of rays launched.
!
!
  call MPI_Allreduce (MPI_IN_PLACE,         &     ! overwrite input array by result
                      ringTics,             &     ! the sum on all processors
                      sim_numRaysLaunched,  &     ! number of sending elements on current processor P
                      FLASH_INTEGER,        &     ! of type integer
                      MPI_Sum,              &     ! kind of reduce operation
                      sim_globalComm,       &     ! global communicator
                      error                 )     ! error handle

  sim_maxRingTicOccupation = maxval (ringTics)
  sim_minRingTicOccupation = minval (ringTics)
  sim_sumRingTicOccupation =    sum (ringTics)

  perfect = perfect .and. (sim_maxRingTicOccupation <= 2)
  perfect = perfect .and. (sim_sumRingTicOccupation == sim_numRaysLaunched)

  deallocate (ringTics)
!
!
!     ...Ready!
!
!
  return
end subroutine sim_doAnalysis
