!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Spectrum/thsc_assembleSpectrum
!!
!! NAME
!!
!!  thsc_assembleSpectrum
!!
!! SYNOPSIS
!!
!!  call thsc_assembleSpectrum (integer, intent (in) :: laserBeam, 
!!                              integer, intent (in) :: detector, 
!!                              integer, intent (in) :: blockCount, 
!!                              integer, intent (in) :: blockList (:), 
!!                              real,    intent (in) :: timeStep,
!!                              real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Assembles the Thomson scattering spectrum for an active specific laser/detector pair. Allocates
!!  interaction region (IR) laser (I) and detector (S) spectrum data by relaunching the batches of
!!  laser beam (I, for incident) rays and corresponding detector screen (S, for scattered) rays for
!!  the specified laser beam onto the domain and transports them through the domain, this time
!!  depositing the laser ray energies. After the relaunch is over, the local I and S spectrum data
!!  for the current processor sits in the corresponding arrays and is combined to determine the
!!  contribution to the overall Thomson spectrum for the current laser/detector pair.
!!
!!  The code consists of the following basic steps:
!!
!!         1) Allocate the interaction region cell data arrays
!!         2) Recreate the complete set of I and S rays on the domain surface
!!            (both, if memory permits, separate otherwise)
!!         3) Follow the rays motion through the domain with I rays depositing energy in the domain
!!         4) Record the interaction region cell data
!!         5) Assemble spectrum contribution from the interaction region cell data
!!
!! ARGUMENTS
!!
!!  laserBeam      : the laser beam ID
!!  detector       : the detector ID
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!  timeStep       : The current time step duration
!!  timeSimulation : current simulation time
!!
!! NOTES
!!          
!!  The current implementation computes the rays path using geometric optics assumptions. The memory
!!  supplied for the rays has to be such it can at least accomodate a complete set of one type (I or S)
!!  of generated rays.
!!
!!***

subroutine thsc_assembleSpectrum (laserBeam, detector, blockCount, blockList, timeStep, timeSimulation)

  use ThomsonScattering_data, ONLY : thsc_cellIR,                   &
                                     thsc_cellIRrayCountI,          &
                                     thsc_cellIRrayCountS,          &
                                     thsc_cellIRrayI,               &
                                     thsc_cellIRrayS,               &
                                     thsc_cellIRstored,             &
                                     thsc_detectors,                &
                                     thsc_globalComm,               &
                                     thsc_globalMe,                 &
                                     thsc_laserBeamDepositedEnergy, &
                                     thsc_laserBeams,               &
                                     thsc_localIRcellCount,         &
                                     thsc_maxIRcellIrayCount,       &
                                     thsc_maxIRcellSrayCount,       &
                                     thsc_maxRayCount,              &
                                     thsc_numberOfAtoms,            &
                                     thsc_rayCount,                 &
                                     thsc_rays,                     &
                                     thsc_scatteredPower

  use Logfile_interface,      ONLY : Logfile_stamp

  use Driver_interface,       ONLY : Driver_abortFlash

  use Timers_interface,       ONLY : Timers_start, &
                                     Timers_stop

  use thsc_interface,         ONLY : thsc_addSpectrum2Detector,       &
                                     thsc_createDetectorRays,         &
                                     thsc_createLaserRays,            &
                                     thsc_createRayTags,              &
                                     thsc_formGlobalSpectrum,         &
                                     thsc_formLocalSpectrum,          &
                                     thsc_traceRays,                  &
                                     thsc_updateRays,                 &
                                     thsc_writeTimeStepSpectrum2Disk

#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Flash.h"
#include "ThomsonScattering.h"

  integer, intent (in) :: laserBeam
  integer, intent (in) :: detector
  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeStep
  real,    intent (in) :: timeSimulation

  logical :: activeLaserBeam, activeDetectorBeam
  logical :: activeRays
  logical :: countRays
  logical :: deflectRays
  logical :: depositEnergy
  logical :: moreRays
  logical :: moveRays
  logical :: powerLossRays
  logical :: recordSpectrumRays
  logical :: tooManyRays

  integer :: error
  integer :: numberOfLaserRays, numberOfDetectorRays, numberOfSpecPoints
!
!
!     ...Allocate the interaction cell data arrays.
!
!
  allocate (thsc_cellIRrayCountI                                                 (1:thsc_localIRcellCount))
  allocate (thsc_cellIRrayCountS                                                 (1:thsc_localIRcellCount))
  allocate (thsc_cellIRstored                                                    (1:thsc_localIRcellCount))
  allocate (thsc_cellIRrayI      (1:IR_RAYI_ATTRCOUNT, 1:thsc_maxIRcellIrayCount, 1:thsc_localIRcellCount))
  allocate (thsc_cellIRrayS      (1:IR_RAYS_ATTRCOUNT, 1:thsc_maxIRcellSrayCount, 1:thsc_localIRcellCount))
  allocate (thsc_cellIR          (1:IR_CELL_ATTRCOUNT +  thsc_numberOfAtoms,      1:thsc_localIRcellCount))

  thsc_cellIRstored    (1:thsc_localIRcellCount) = .false.
  thsc_cellIRrayCountI (1:thsc_localIRcellCount) = 0
  thsc_cellIRrayCountS (1:thsc_localIRcellCount) = 0
!
!
!     ...Relaunch the current laser and associated detector beams.
!
!
  call Logfile_stamp ('Assemble Thomson Spectrum ...','[Diagnostics]')
  call Timers_start  ("Assemble Thomson Spectrum")

  numberOfLaserRays    = thsc_laserBeams (laserBeam) % numberOfRays
  numberOfDetectorRays = thsc_detectors  (detector)  % numberOfRays

  tooManyRays =     (numberOfLaserRays    > thsc_maxRayCount) &
               .or. (numberOfDetectorRays > thsc_maxRayCount)

  if (tooManyRays) then
      call Driver_abortFlash ("thsc_assembleSpectrum: Too many laser and/or detector rays!")
  end if

  activeLaserBeam    = numberOfLaserRays                        <= thsc_maxRayCount
  activeDetectorBeam = numberOfLaserRays + numberOfDetectorRays <= thsc_maxRayCount

  do while (activeLaserBeam .or. activeDetectorBeam)
!
!
!     ...Create current batch of laser (and, memory permitting) detector rays and their
!        unique global tags. If the detector rays were not created on the first pass, they
!        will be created on the second pass. There are two possible ray memory scenarios:
!
!        1) Ray memory >= both sets of laser beam and detector rays. In this case
!                         we have activeLaserBeam = true and activeDetectorBeam = true.
!                         Create both sets of rays at once.
!
!        2) Ray memory <  both sets of laser beam and detector rays. In this case
!                         we have activeLaserBeam = true and activeDetectorBeam = false.
!                         Create only the laser beam rays, set activeLaserBeam = false
!                         and revert activeDetectorBeam = true. In a second pass then
!                         create only the detector rays.
!
!        Needles to say that scenario 2) will use more computation time, as two entire
!        sets of rays have to be traced through the domain twice.
!
!
     call Timers_start       ("Create Rays")

     thsc_rayCount = 0       ! local processor count

     if (activeLaserBeam .and. activeDetectorBeam) then

         call thsc_createLaserRays    (laserBeam, blockCount, blockList, timeStep, timeSimulation)
         call thsc_createDetectorRays (detector,  blockCount, blockList)
         activeLaserBeam    = .false.
         activeDetectorBeam = .false.

     else if (activeLaserBeam) then

         call thsc_createLaserRays    (laserBeam, blockCount, blockList, timeStep, timeSimulation)
         activeLaserBeam    = .false.
         activeDetectorBeam = .true.

     else if (activeDetectorBeam) then

         call thsc_createDetectorRays (detector,  blockCount, blockList)
         activeDetectorBeam = .false.

     end if

     moveRays = .false.      ! because ray block ID's are valid at creation

     call thsc_updateRays    (moveRays) 
     call thsc_createRayTags ()
     call Timers_stop        ("Create Rays")
!
!
!     ...Transport the current batch of laser/detector rays created through the domain and
!        record the interaction region (IR) cells laser (I) and detector (S) data necessary
!        for assembling the final Thomson spectrum. The rays will loose power as they
!        traverse the domain. Also this time deposit the laser energy in the domain, if this
!        is the first time the laser is used. Note that ray power loss and energy deposit
!        are independent actions, i.e. there can be ray power loss but no energy deposited.
!        This happens for example when multiple detectors are used for one laser beam. Then
!        each laser/detector pair will need to consider ray power loss, but only once the laser
!        beam deposits its energy into the domain.
!
!
     moveRays           = .true.
     activeRays         = .true.
     countRays          = .false.
     deflectRays        = .not. thsc_detectors  (detector) % noRayDeflection
     powerLossRays      = .not. thsc_detectors  (detector) % noRayPowerLoss
     depositEnergy      = .not. thsc_laserBeamDepositedEnergy (laserBeam)
     recordSpectrumRays = .true.

     do while (activeRays)

        call Timers_start     ("Trace Rays")
        call thsc_traceRays   (timeStep, countRays, deflectRays, powerLossRays, depositEnergy, recordSpectrumRays)
        call thsc_updateRays  (moveRays)
        call Timers_stop      ("Trace Rays")

        moreRays = (thsc_rayCount > 0)

        if (moreRays) then
            moreRays = any (thsc_rays (TRAY_BLCK, 1:thsc_rayCount) /= real (NONEXISTENT))
        end if

        call MPI_Allreduce (moreRays,        &
                            activeRays,      &
                            1,               &
                            MPI_LOGICAL,     &
                            MPI_LOR,         &
                            thsc_globalComm, &
                            error            )

     end do

  end do

  if (depositEnergy) then
      thsc_laserBeamDepositedEnergy (laserBeam) = .true.
  end if
!
!
!     ...We are ready to assemble the Thomson spectrum for the current laser/detector pair. Form the
!        local contribution to the spectrum first, then form the global spectrum on the master and
!        add it on to the detector spectrum.
!
!
  numberOfSpecPoints = thsc_detectors (detector) % numberOfSpecPoints

  allocate (thsc_scatteredPower (1:numberOfSpecPoints))

  thsc_scatteredPower (1:numberOfSpecPoints) = 0.0

  call Timers_start               ("Form Spectra")
  call thsc_formLocalSpectrum     (laserBeam, detector)
  call thsc_formGlobalSpectrum    ()
  call thsc_addSpectrum2Detector  (detector)
  call Timers_stop                ("Form Spectra")
!
!
!     ...If not skipped, write current time step Thomson spectrum to disk, using the current simulation
!        time as file label.
!
!
  if (.not. thsc_detectors (detector) % skipTimeResolve) then
       call thsc_writeTimeStepSpectrum2Disk  (detector, timeSimulation)
  end if
!
!
!     ...Do some final chores.
!
!
  deallocate (thsc_cellIRrayCountI)
  deallocate (thsc_cellIRrayCountS)
  deallocate (thsc_cellIRstored)
  deallocate (thsc_cellIRrayI)
  deallocate (thsc_cellIRrayS)
  deallocate (thsc_cellIR)
  deallocate (thsc_scatteredPower)

  call Timers_stop   ("Assemble Thomson Spectrum")
  call Logfile_stamp ('Finished Assemble Thomson Spectrum','[Diagnostics]')
!
!
!     ...Done for now!
!
!
  return
end subroutine thsc_assembleSpectrum
