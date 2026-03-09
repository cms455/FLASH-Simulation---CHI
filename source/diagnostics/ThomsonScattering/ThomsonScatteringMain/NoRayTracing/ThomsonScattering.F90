!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/ThomsonScattering
!!
!! NAME
!!
!!  ThomsonScattering
!!
!! SYNOPSIS
!!
!!  call ThomsonScattering (integer, intent (in) :: blockCount, 
!!                      integer, intent (in) :: blockList (:),
!!                      real,    intent (in) :: timeStep,
!!                      real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Launches proble laser(s) onto / in the domain and records enough information
!!  for detector locations(s) to produce Thomson-scattering spectra in postprocessing.
!!
!!  This is the driver routine for Thomson scattering at a particular
!!  time during the simulation. The domain structure and properties are assumed
!!  to remain frozen during the scattering process.
!!
!!  The probe laser and scattered light do not act back on the domain, hence no domain
!!  update is necessary.
!!
!!  The code iterates over all cells in all (leaf) blocks and computes
!!  and then stores the data necessary to compute the intensity
!!  that each such location contributes to the scattered light spectrum
!!  at a detector location.
!!
!! ARGUMENTS
!!
!!  blockCount      : Number of blocks on current processor
!!  blockList       : All block ID numbers. The blockList should only
!!                    include LEAF blocks.
!!  timeSimulation  : current simulation time
!!
!! NOTES
!!          
!!  The current implementation can handle more than one probe beam and more
!!  than one detector screen. The ray paths are calculated using classical
!!  Newton mechanics and are deflected due to average electrical and magnetic
!!  fields in each cell.
!!
!!***

subroutine ThomsonScattering (blockCount, blockList, timeStep, timeSimulation)

  use ThomsonScattering_data, ONLY : thsc_beams,            &
                                 thsc_globalComm,       &
                                 thsc_meshMe,         &
                                 thsc_rayCount,      &
                                 thsc_numCritSumWarnings,      &
                                 thsc_numCritWarnings,         &
                                 thsc_numHighAttenWarnings,    &
                                 thsc_numMaxRayWarnings,       &
                                 thsc_numRayLenWarnings,       &
                                 thsc_computeSpectra,          &
                                 thsc_detectorFileIntervalStep,thsc_detectorFileIntervalTime, &
                                 thsc_spectrumFileIntervalStep,thsc_spectrumFileIntervalTime, &
                                 thsc_lastDetectorFileStep,thsc_lastDetectorFileTime, &
                                 thsc_lastSpectrumFileStep,thsc_lastSpectrumFileTime, &
                                 thsc_wantAnyDetectorFile ,thsc_wantAnySpectrumFile , &
                                 thsc_doIntegrate,             &
                                 thsc_useThomsonScattering

  use Logfile_interface,  ONLY : Logfile_stamp

  use Driver_interface,   ONLY : Driver_abortFlash, Driver_getNStep

  use Timers_interface,   ONLY : Timers_start, &
                                 Timers_stop

  use thsc_interface,       ONLY : thsc_closeDetectorFiles,      &
                                 thsc_flushDetectorData2Disk, &
                                 thsc_openDetectorFiles,       &
                                 thsc_rayLoop,                 &
                                 thsc_prune1,                  &
                                 thsc_prune2,                  &
                                 thsc_integrate
#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Flash.h"
#include "ThomsonScattering.h"


  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeStep
  real,    intent (in) :: timeSimulation

  logical :: activeBeams, laserIsOn
  logical :: newPulseSection
  integer :: nstep

!
!
!     ...Check if Thomson scattering is used at all. If not, return at once.
!
!
  If (.not. thsc_useThomsonScattering) then
       return
  end if

  call Timers_start ("ThomsonScattering")
!
!
!     ...Check, if there are active probe beams. A probe beam is considered
!        inactive, if the launching time is still less than the simulation time.
!        Once the simulation time gets passed the launching time, the beam is
!        activated and remains so until all its rays have been processed.
!
!
  laserIsOn  = any (      (timeSimulation >= thsc_beams (:) % pulseStartingTime) &
                    .and. (timeSimulation <= thsc_beams (:) % pulseEndingTime)   )

  activeBeams = laserIsOn
  if (laserIsOn) then
     newPulseSection = thsc_anyNewPulseSection(timeSimulation)
  end if
  if (laserIsOn) then
     thsc_wantAnyDetectorFile = .TRUE.
     thsc_wantAnySpectrumFile = thsc_computeSpectra
     if (.NOT. newPulseSection) then
        nstep = -HUGE(nstep)
        if (thsc_detectorFileIntervalTime > 0.0) then
           if (.NOT.(timeSimulation .GE. thsc_lastDetectorFileTime+thsc_detectorFileIntervalTime)) then
              thsc_wantAnyDetectorFile = .FALSE.
           end if
        end if
        if ((.NOT.thsc_wantAnyDetectorFile.OR.thsc_detectorFileIntervalTime.LE.0.0) .AND. thsc_detectorFileIntervalStep > 1) then
           call Driver_getNStep(nstep)
           thsc_wantAnyDetectorFile = (nstep .GE. thsc_lastDetectorFileStep+thsc_detectorFileIntervalStep)
        end if

        if (thsc_spectrumFileIntervalTime > 0.0) then
           if (.NOT.(timeSimulation .GE. thsc_lastSpectrumFileTime+thsc_spectrumFileIntervalTime)) then
              thsc_wantAnySpectrumFile = .FALSE.
           end if
        end if
        if ((.NOT.thsc_wantAnySpectrumFile.OR.thsc_spectrumFileIntervalTime.LE.0.0) .AND. thsc_spectrumFileIntervalStep > 1) then
           if (nstep == -HUGE(nstep)) call Driver_getNStep(nstep)
           thsc_wantAnySpectrumFile = (nstep .GE. thsc_lastSpectrumFileStep+thsc_spectrumFileIntervalStep)
        end if

        if (.NOT.thsc_wantAnyDetectorFile .AND. .NOT.thsc_wantAnySpectrumFile) activeBeams = .FALSE.
     end if
  else
     thsc_wantAnyDetectorFile = .FALSE.
     thsc_wantAnySpectrumFile = .FALSE.
  end if



  if (activeBeams) then
     call Logfile_stamp ('Starting ThomsonScattering ...','[Diagnostics]')

     thsc_numCritWarnings      = 0 !reset warnings counter
     thsc_numCritSumWarnings   = 0 !reset warnings counter
     thsc_numHighAttenWarnings = 0 !reset warnings counter
     thsc_numMaxRayWarnings    = 0 !reset warnings counter
     thsc_numRayLenWarnings    = 0 !reset warnings counter
!
!
!     ...Transport the rays created through the domain and record them
!        on the detector screens as screen rays.
!
!
     call Timers_start ("Transport Rays")
#ifdef DEBUG_THOMSONSCATTERING
     print*,'Proc',thsc_meshMe,' about to enter thsc_rayLoop'
#endif
     call thsc_rayLoop(blockCount, blockList, timeSimulation)

     call Timers_stop ("Transport Rays")


     call Timers_start ("Integrate")
#ifdef DEBUG_THOMSONSCATTERING
     print*,'Proc',thsc_meshMe,' about to enter thsc_rescaleBeamPowers'
#endif
     call thsc_rescaleBeamPowers (timeSimulation)
!!$     print*,'done with rescaleBeamPower.'

     if (thsc_doIntegrate) then
     ! "Integrate" along rays
#ifdef DEBUG_THOMSONSCATTERING
        print*,'Proc',thsc_meshMe,' about to enter thsc_integrate'
#endif
        call thsc_integrate(blockCount, blockList, leg=1)
!!$     print*,'done with inte.'
     end if

     call Timers_stop ("Integrate")


     call Timers_start ("prune 1")
     ! Prune rays, compute some summary diagnostic values, fill diagnostic UNK variables
#ifdef DEBUG_THOMSONSCATTERING
     print*,'Proc',thsc_meshMe,' about to enter thsc_prune1'
#endif
     call thsc_prune1(blockCount, blockList)
!!$     print*,'done with 1st pruning.'

     call Timers_stop ("prune 1")

     if (thsc_doIntegrate) then
        call Timers_start ("Integrate 2")

     ! "Integrate" along rays
#ifdef DEBUG_THOMSONSCATTERING
        print*,'Proc',thsc_meshMe,' about to enter thsc_integrate leg #2'
#endif
        call thsc_integrate(blockCount, blockList, leg=2)
        
        call Timers_stop ("Integrate 2")
     end if

     call Timers_start ("prune 2")
     ! Prune rays, compute some summary diagnostic values, fill diagnostic UNK variables
#ifdef DEBUG_THOMSONSCATTERING
     print*,'Proc',thsc_meshMe,' about to enter thsc_prune2'
#endif
     call thsc_prune2(blockCount, blockList)
!!$     print*,'done with 2nd pruning.'

     call Timers_stop ("prune 2")


!
!
!     ...Store the collected set of screen rays to disk by writing them out
!        to detector-specific files.
!
!

#ifdef DEBUG_THOMSONSCATTERING
     print*,'Proc',thsc_meshMe,' about to enter thsc_openDetectorFiles'
#endif
     call thsc_openDetectorFiles (timeSimulation)


     call Timers_start ("Screen Rays -> Disk")

#ifdef DEBUG_THOMSONSCATTERING
     print*,'Proc',thsc_meshMe,' about to enter thsc_flushDetectorData2Disk'
#endif
     call thsc_flushDetectorData2Disk ()

     call Timers_stop ("Screen Rays -> Disk")
!
!
!     ...Check, if some probe beams are still active, in which case we have to
!        create the next set of rays, trace them through the domain and record
!        them on the detector screens.
!
!
     activeBeams = .TRUE. ! .FALSE.

  end if

!!$     print*,'Proc',thsc_meshMe,' about to enter thsc_closeDetectorFiles'
  call thsc_closeDetectorFiles ()

  if (activeBeams) call Logfile_stamp ('Finished ThomsonScattering','[Diagnostics]')

  call Timers_stop ("ThomsonScattering")

!
!
!     ...Done for now!
!
!
  return

contains

  logical function thsc_anyNewPulseSection(t)
    use Driver_interface,          ONLY : Driver_getDt
    use ut_interpolationInterface, ONLY : ut_hunt
    use ThomsonScattering_data,    ONLY : thsc_pulses, &
         thsc_pulseNumberOfSections, &
         thsc_beams, &
         thsc_numberOfBeams
#include "Flash_mpi_implicitNone.fh"

    real, intent(IN) :: t

    real         :: timeMin, timeMax, timeStep
    integer,save :: i0 = 1
    integer      :: i1, pulseNumber, numberOfSections, ibeam

    call Driver_getDt(timeStep)
    timeMin = t - timeStep
    timeMax = t

    thsc_anyNewPulseSection = .FALSE.
    do ibeam = 1, thsc_numberOfBeams
       pulseNumber = thsc_beams (ibeam) % pulseNumber
       numberOfSections = thsc_pulseNumberOfSections    (pulseNumber)
       call ut_hunt(thsc_pulses(:,pulseNumber)%pulseTime,numberOfSections,timeMin,i0)
       i1 = i0
       call ut_hunt(thsc_pulses(:,pulseNumber)%pulseTime,numberOfSections,timeMax,i1)
       if (i0 .NE. i1) then
          thsc_anyNewPulseSection = .TRUE.
          EXIT
       end if
    end do
  end function thsc_anyNewPulseSection

end subroutine ThomsonScattering
