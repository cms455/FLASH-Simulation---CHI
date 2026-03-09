!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/InteractionRegion/thsc_findInteractionRegion
!!
!! NAME
!!
!!  thsc_findInteractionRegion
!!
!! SYNOPSIS
!!
!!  call thsc_findInteractionRegion (integer, intent (in) :: laserBeam, 
!!                                   integer, intent (in) :: detector, 
!!                                   integer, intent (in) :: blockCount, 
!!                                   integer, intent (in) :: blockList (:), 
!!                                   real,    intent (in) :: timeStep,
!!                                   real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Determines the Thomson scattering interaction region for an active specific laser/detector pair, identified
!!  by their corresponding ID's. Launches batches of laser beam (I, for incident) rays and corresponding detector
!!  screen (S, for scattered) rays for a specific laser beam onto the domain and transports them through the
!!  domain without domain update. The Thomson scattering interaction region is defined as those cells in the
!!  domain, which will be hit by both I and S rays. Both type of rays are allowed to refract inside the domain.
!!  The I rays will not change the domain (increase temperature), i.e. the I rays will not deposit energy as
!!  they traverse the domain. The same frequency of the S rays is used as the I ray frequency, although in a
!!  true Thomson scattering experiment the S rays will have a spread of frequencies due to the velocity of the
!!  electrons.
!!
!!  The code consists of the following basic steps:
!!
!!         1) Create the complete set of I and S rays on the domain surface
!!            (both, if memory permits, separate otherwise)
!!         2) Follow the rays motion through the domain
!!         3) Record how many I and S rays hit each cell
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
!!  of generated rays. This memory requirement is checked at initialization level.
!!
!!***

subroutine thsc_findInteractionRegion (laserBeam, detector, blockCount, blockList, timeStep, timeSimulation)

  use ThomsonScattering_data, ONLY : thsc_detectors,     &
                                     thsc_globalComm,    &
                                     thsc_globalMe,      &
                                     thsc_laserBeams,    &
                                     thsc_maxRayCount,   &
                                     thsc_rayCount,      &
                                     thsc_rays

  use Logfile_interface,      ONLY : Logfile_stamp

  use Driver_interface,       ONLY : Driver_abortFlash

  use Timers_interface,       ONLY : Timers_start, &
                                     Timers_stop

  use thsc_interface,         ONLY : thsc_createDetectorRays,  &
                                     thsc_createLaserRays,     &
                                     thsc_createRayTags,       &
                                     thsc_monitorIRstatistics, &
                                     thsc_traceRays,           &
                                     thsc_updateRays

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
  integer :: numberOfLaserRays, numberOfDetectorRays
!
!
!     ...The current laser beam, as identified by its ID, is for sure active and both the
!        laser beam and the corresponding detector beam have their maximum number of rays.
!        The laser rays created will be given the appropriate energy corresponding to the
!        current time frame (simulation time + time step), although it is not needed for
!        finding the interaction region. When exiting this routine, all the rays from both
!        the laser and the detector have been traced through the domain and the interation
!        region has been recorded.
!
!        The complete set of rays of either the laser beam or the detector must fit in the
!        supplied ray memeory. If either the laser beam or the detector contains a larger
!        amount of rays, the program will abort.
!
!
  call Logfile_stamp ('Find Interaction Region ...','[Diagnostics]')
  call Timers_start  ("Find Interaction Region")

  numberOfLaserRays    = thsc_laserBeams (laserBeam) % numberOfRays
  numberOfDetectorRays = thsc_detectors  (detector)  % numberOfRays

  tooManyRays =     (numberOfLaserRays    > thsc_maxRayCount) &
               .or. (numberOfDetectorRays > thsc_maxRayCount)

  if (tooManyRays) then
      call Driver_abortFlash ("thsc_findInteractionRegion: Too many laser and/or detector rays!")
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
!        record the cells they are crossing.
!
!
     moveRays           = .true.
     activeRays         = .true.
     countRays          = .true.
     deflectRays        = .not. thsc_detectors (detector) % noRayDeflection
     powerLossRays      = .false.
     depositEnergy      = .false.
     recordSpectrumRays = .false.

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
!
!
!     ...At this stage all laser beam (I) and detector (S) rays have been launched and transported
!        through the domain. The block list on the current processor can have now cells which have
!        both incident laser rays and detector rays. These cells, characterized by their I and S
!        count > 0, need to be identified and appropriate maximum counters need to be established.
!        After these interaction region cells have been identified, record interaction region
!        statistics on the monitor file for the present laser beam/detector pair.
!
!
  call Timers_start       ("Count IR Cells")
  call thsc_countIRcells  (blockCount, blockList)
  call Timers_stop        ("Count IR Cells")

  call thsc_monitorIRstatistics (laserBeam, detector)
!
!
!     ...Do some final chores.
!
!
  call Timers_stop   ("Find Interaction Region")
  call Logfile_stamp ('Finished Find Interaction Region','[Diagnostics]')
!
!
!     ...Done for now!
!
!
  return
end subroutine thsc_findInteractionRegion
