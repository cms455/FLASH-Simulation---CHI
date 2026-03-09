!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ThomsonScattering
!!
!! NAME
!!
!!  ThomsonScattering
!!
!! SYNOPSIS
!!
!!  call ThomsonScattering (integer, intent (in) :: blockCount, 
!!                          integer, intent (in) :: blockList (:), 
!!                          real,    intent (in) :: timeStep,
!!                          real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Main Thomson scattering routine controlling the actions to be performed during the current
!!  time step, for each active laser/detector pair:
!!
!!         1) finding and characterizing the Thomson scattering interaction region
!!         2) collecting the laser and detector ray info and assemble the Thomson spectrum
!!
!!  The routine calls two subroutines, each handling the above 2 steps.
!!
!! ARGUMENTS
!!
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!  timeStep       : The current time step duration
!!  timeSimulation : current simulation time
!!
!! NOTES
!!
!!  The routine is detector driven, meaning that in order to find all active laser/detector
!!  pairs, the main loop is over all detectors and each laser associated with a particular
!!  detector is checked for activeness. In this way scattered radiation from a particular laser
!!  beam can be recorded on many different detectors. However, NO detector can accumulate
!!  spectra from many laser beams. If the latter case is wanted, then the user has to specify
!!  many different detectors associated with the same laser beam and sum up the spectra afterwards.
!!
!!***

subroutine ThomsonScattering (blockCount, blockList, timeStep, timeSimulation)

  use ThomsonScattering_data, ONLY : thsc_currentStepNumber,        &
                                     thsc_detectors,                &
                                     thsc_energyInTimestep,         &
                                     thsc_energyOutTimestep,        &
                                     thsc_globalMe,                 &
                                     thsc_laserBeamDepositedEnergy, &
                                     thsc_laserBeams,               &
                                     thsc_monitorFileUnit,          &
                                     thsc_numberOfDetectors,        &
                                     thsc_numberOfLaserBeams,       &
                                     thsc_printEnergyInfo,          &
                                     thsc_useThomsonScattering

  use Logfile_interface,      ONLY : Logfile_stamp

  use Grid_interface,         ONLY : Grid_getBlkPtr,    &
                                     Grid_releaseBlkPtr

  use Driver_interface,       ONLY : Driver_abortFlash, &
                                     Driver_getNStep

  use Timers_interface,       ONLY : Timers_start, &
                                     Timers_stop

  use thsc_interface,         ONLY : thsc_assembleSpectrum,       &
                                     thsc_closeEnergyProfileFile, &
                                     thsc_closeMonitorFile,       &
                                     thsc_findInteractionRegion,  &
                                     thsc_openEnergyProfileFile,  &
                                     thsc_openMonitorFile,        &
                                     thsc_printEnergyStamp,       &
                                     thsc_updateEnergy,           &
                                     thsc_updatePlasma,           &
                                     thsc_writeSpectra2Disk

  implicit none

#include "Flash.h"
#include "constants.h"

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeStep
  real,    intent (in) :: timeSimulation

  logical :: laserBeamActive
  logical :: writeSpectra2Disk

  integer :: block, blockID
  integer :: detector
  integer :: laserBeam

  real, pointer :: solnData (:,:,:,:)
!
!
!     ...Check, if Thomson scattering is needed at all. If not, return at once.
!
!
  if (.not. thsc_useThomsonScattering) then
       return
  end if
!
!
!     ...Check for an active laserbeam. Return, if none found.
!
!
  laserBeamActive = any (      (timeSimulation + timeStep > thsc_laserBeams (:) % pulseStartingTime) &
                         .and. (timeSimulation            < thsc_laserBeams (:) % pulseEndingTime)   )

  if (.not. laserBeamActive) then
       return
  end if
!
!
!     ...If this is the last call where there are active laserbeams, initiate writeout of all
!        accumulated spectra to disk.
!
!
  writeSpectra2Disk = all (timeSimulation + timeStep >= thsc_laserBeams (:) % pulseEndingTime)
!
!
!     ...Preparatory steps: get the current step number and set up the detector file names
!        to be used during the current time step. Open the monitor file and the energy
!        profile file.
!
!
  call Driver_getNStep             (thsc_currentStepNumber)
  call thsc_openMonitorFile        ()
  call thsc_openEnergyProfileFile  ()

  call Logfile_stamp ('Starting Thomson Scattering ...','[Diagnostics]')
  call Timers_start  ("Thomson Scattering")
!
!
!     ...Initialize the timestep energy accumulation variables and prepare for deposition of
!        all laser energies during the current time step. Since there can be many detectors
!        recording spectra from the same laser, we have to make sure, that the laser deposits
!        its energy only once using the laser energy deposition status array. In any case, if
!        no energy deposition is wanted for a particular laser, then we set its energy deposition
!        status as true, as then the energy deposition will be skipped for that particular laser.
!
!
  thsc_energyInTimestep  = 0.0
  thsc_energyOutTimestep = 0.0

  do block = 1, blockCount
     blockID = blockList (block)
     call Grid_getBlkPtr (blockID, solnData, CENTER)
     solnData (DEPO_VAR,:,:,:) = 0.0
     call Grid_releaseBlkPtr (blockID, solnData, CENTER)
  end do

  do laserBeam = 1, thsc_numberOfLaserBeams
     thsc_laserBeamDepositedEnergy (laserBeam) = thsc_laserBeams (laserBeam) % noEnergyDeposition
  end do
!
!
!     ...Main loop over all detectors. Check, if each detector is associated with an active laser beam
!        and add the spectral contribution of this laser to the detector. Call the 2 Thomson scattering
!        routines for each active Thomson laser beam/detector pair. Reinitialize the counting variables
!        in the 'unk' array for each such pair.
!
!
  do detector = 1, thsc_numberOfDetectors

     laserBeam = thsc_detectors (detector) % laserBeam
     laserBeamActive =       (timeSimulation + timeStep > thsc_laserBeams (laserBeam) % pulseStartingTime) &
                       .and. (timeSimulation            < thsc_laserBeams (laserBeam) % pulseEndingTime)

     if (laserBeamActive) then

         do block = 1, blockCount
            blockID = blockList (block)
            call Grid_getBlkPtr (blockID, solnData, CENTER)
            solnData (ICNT_VAR,:,:,:) = 0.0
            solnData (SCNT_VAR,:,:,:) = 0.0
            call Grid_releaseBlkPtr (blockID, solnData, CENTER)
         end do

         call thsc_findInteractionRegion (laserBeam, detector, blockCount, blockList, timeStep, timeSimulation)
         call thsc_assembleSpectrum      (laserBeam, detector, blockCount, blockList, timeStep, timeSimulation)

     end if
  end do
!
!
!     ...At this stage all active laser/detector pairs have generated their spectra and the laser
!        energy of all lasers has been deposited. Update the plasma and the energy info.
!
!
  call thsc_updatePlasma (blockCount, blockList)
  call thsc_updateEnergy ()

  if (thsc_printEnergyInfo) then
      call thsc_printEnergyStamp (timeStep, timeSimulation)
  end if
!
!
!     ...Write out all accumulated spectra, if requested.
!
!
  if (writeSpectra2Disk) then
      call thsc_writeSpectra2Disk ()
  end if

  call Timers_stop   ("Thomson Scattering")
  call Logfile_stamp ('Finished Thomson Scattering','[Diagnostics]')
!
!
!     ...Close the monitor file and the energy profile file.
!
!
  call thsc_closeMonitorFile        ()
  call thsc_closeEnergyProfileFile  ()
!
!
!     ...Done for now!
!
!
  return
end subroutine ThomsonScattering
