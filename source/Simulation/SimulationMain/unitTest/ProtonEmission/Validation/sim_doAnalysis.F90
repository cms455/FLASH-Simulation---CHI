!!****if* source/Simulation/SimulationMain/unitTest/ProtonEmission/Validation/sim_doAnalysis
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
!!  This routine analyzes the proton emission results. It gets the data recorded
!!  on the proton detector screen and compares it to the theoretically expected
!!  results.
!!
!! ARGUMENTS
!!
!!  perfect : the success indicator for the simulation
!!
!!***

subroutine sim_doAnalysis (perfect)

  use Simulation_Data,         ONLY : sim_baseName,            &
                                      sim_globalComm,          &
                                      sim_globalMe,            &
                                      sim_magneticFluxDensity, &
                                      sim_screenX,             &
                                      sim_screenY,             &
                                      sim_xCenter,             &
                                      sim_zCenter
                                      
  use ProtonEmission_Data,     ONLY : pem_detectorLNwriteFormat, &
                                      pem_MeV2erg,               &
                                      pem_protonChargePerMass,   &
                                      pem_protonMass,            &
                                      pem_speedOfLight

  use Driver_interface,        ONLY : Driver_abortFlash

#include "Flash_mpi_implicitNone.fh"

#include "Flash.h"
#include "constants.h"

  logical, intent (out) :: perfect

  character (len = MAX_STRING_LENGTH) :: fileName

  logical :: fileExists

  integer :: error
  integer :: fileRecordLength
  integer :: fileUnit
  integer :: n, nProtons
  integer :: ut_getFreeFileUnit

  real    :: c,m,E,v

  real    :: B, Blimit
  real    :: deltaR
  real    :: Dy
  real    :: minDeltaR, maxDeltaR
  real    :: r,x,y
  real    :: Qm
  real    :: sumDeltaR, thrDeltaR
  real    :: v0
!
!
!     ...The 'perfect' indicator will be set initially to false as a default on all
!        processors. Only the master processor performs the analysis and has thus the
!        possibility to change its status to true. The logical status of this indicator
!        will be broadcast from the master to all processors after the analysis has been
!        performed.
!
!
  perfect = .false.

  if (sim_globalMe == MASTER_PE) then

      fileName = trim (sim_baseName) // "EmissionProtonDetector01"

      inquire (file = fileName, exist = fileExists)

      if (fileExists) then
          fileUnit = ut_getFreeFileUnit ()
          open (fileUnit, file = fileName)

          nProtons = 0
          do
            read (fileUnit, pem_detectorLNwriteFormat, end=10) x,y
            nProtons = nProtons + 1
          end do

 10       allocate (sim_screenX (1:nProtons))
          allocate (sim_screenY (1:nProtons))

          rewind (fileUnit)

          do n = 1,nProtons
             read (fileUnit, pem_detectorLNwriteFormat) x,y
             sim_screenX (n) = x
             sim_screenY (n) = y
          end do
      else
          call Driver_abortFlash ('Proton detector file does not exist!')
      endif
!
!
!     ...Analyze the proton (x,y) pairs.
!
!
      perfect = .false.

      do n = 1,nProtons
         x = sim_screenX (n)           ! these are rescaled [0-1] screen numbers
         y = sim_screenY (n)           ! these are rescaled [0-1] screen numbers
         x = x * 3.0                   ! expand to true detector size
         y = y * 3.0                   ! expand to true detector size
         x = x - sim_xCenter           ! measure radius from detector center
         y = y - sim_zCenter           ! measure radius from detector center
         r = sqrt (x * x + y * y)      ! radius from detector screen center
      end do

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
