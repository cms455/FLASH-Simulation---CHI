!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayImaging
!!
!! NAME
!!
!!  XrayImaging
!!
!! SYNOPSIS
!!
!!  call XrayImaging (integer, intent (in) :: blockCount, 
!!                    integer, intent (in) :: blockList (:), 
!!                    real,    intent (in) :: timeStep,
!!                    real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Launches batches of detector X-rays onto the domain and records their attenuation on
!!  the detector screen(s). This is the driver routine for X-ray imaging at a particular
!!  time during the simulation. The domain structure and properties are assumed to
!!  remain frozen during the traversion of the X-rays.
!!
!!  Currently the X-rays do not interact with the domain, hence no domain update
!!  is necessary.
!!
!!  The code consists of the following basic steps:
!!
!!         1) Create the detector X-rays
!!         2) Record the X-rays attenuation through the domain
!!         3) Record each X-ray intensity on the detector file(s)
!!
!!  The code can handle a larger number of X-rays than there is memory available
!!  by sending batches of X-rays and reusing available memory.
!!
!! ARGUMENTS
!!
!!  blockCount      : Number of blocks on current processor
!!  blockList       : All block ID numbers
!!  timeStep        : The current time step duration
!!  timeSimulation  : current simulation time
!!
!! NOTES
!!          
!!  The current implementation can handle more than one X-ray detector. The X-ray
!!  paths are straight lines through the domain.
!!
!!***

subroutine XrayImaging (blockCount, blockList, timeStep, timeSimulation)

  use XrayImaging_data,   ONLY : xray_currentStepNumber, &
                                 xray_detectors,         &
                                 xray_detectorsBatchNr,  &
                                 xray_globalComm,        &
                                 xray_globalMe,          &
                                 xray_monitorFileUnit,   &
                                 xray_printXrays,        &
                                 xray_screenXrayCount,   &
                                 xray_tagMax,            &
                                 xray_timeSimulation,    &
                                 xray_useXrayImaging,    &
                                 xray_XrayCount,         &
                                 xray_Xrays

  use Logfile_interface,  ONLY : Logfile_stamp

  use Driver_interface,   ONLY : Driver_abortFlash, &
                                 Driver_getNStep

  use Timers_interface,   ONLY : Timers_start, &
                                 Timers_stop

  use xray_interface,     ONLY : xray_closeDetectorFiles,    &
                                 xray_closeMonitorFile,      &
                                 xray_createXrays,           &
                                 xray_createXrayTags,        &
                                 xray_flushScreenXrays2Disk, &
                                 xray_openDetectorFiles,     &
                                 xray_openMonitorFile,       &
                                 xray_printXraysData,        &
                                 xray_traceXrays,            &
                                 xray_updateXrays

#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Flash.h"
#include "XrayImaging.h"


  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeStep
  real,    intent (in) :: timeSimulation

  logical :: activeDetectors
  logical :: activeXrays
  logical :: moreXrays
  logical :: moveXrays

  integer :: detectorsBatchNr
  integer :: error
!
!
!     ...Check, if X-ray imaging is needed at all. If not, return at once.
!
!
  if (.not. xray_useXrayImaging) then
       return
  end if
!
!
!     ...Check, if there are active X-ray detectors. A X-ray detector is considered
!        inactive, if either the detector X-ray recording time is still less than the
!        simulation time or all X-rays from each pixel in the detector have been
!        processed. Once the simulation time gets passed the detector X-ray recording
!        time, the detector is activated and remains so until all its X-rays have been
!        processed. When the number of unprocessed X-rays in a detector has dropped
!        to 0, the detector is also considered inactive.
!
!
  activeDetectors = any (      xray_detectors (:) % time2record      <= timeSimulation  &
                         .and. xray_detectors (:) % unprocessedXrays >  0               )

  if (activeDetectors) then
      call Logfile_stamp          ('Starting X-ray Imaging ...','[Diagnostics]')
      call Timers_start           ("XrayImaging")
      call Driver_getNStep        (xray_currentStepNumber)
      call xray_openDetectorFiles (timeSimulation)      ! only on master
      call xray_openMonitorFile   ()                    ! only on master

      if (xray_globalMe == MASTER_PE) then
          write (xray_monitorFileUnit,'(/)')
          write (xray_monitorFileUnit,'(a,i5)') ' CURRENT STEP NUMBER = ',xray_currentStepNumber
          write (xray_monitorFileUnit,'(/)')
      end if

  else
      return
  end if

  xray_tagMax = 0                         ! start unique X-ray tag labels
  xray_timeSimulation = timeSimulation    ! copy for further use
!
!
!     ...Loop over the active detectors.
!
!
  detectorsBatchNr = 0

  do while (activeDetectors)

     detectorsBatchNr = detectorsBatchNr + 1
     xray_detectorsBatchNr = detectorsBatchNr    ! copy for further use

     moveXrays  = .false.       ! because X-ray block ID's are valid at creation

     xray_XrayCount = 0         ! local processor counts
     xray_screenXrayCount = 0   !

     call Timers_start        ("Create Xrays")
     call xray_createXrays    (blockCount, blockList, timeSimulation)
     call xray_updateXrays    (moveXrays) 
     call xray_createXrayTags ()
     call Timers_stop         ("Create Xrays")

     if (xray_printXrays) then
         call xray_printXraysData (detectorsBatchNr, xray_globalMe, timeSimulation, 1)
     end if
!
!
!     ...Process the current batch of X-rays created and record them on the detector(s).
!
!
     moveXrays   = .true.
     activeXrays = .true.

     do while (activeXrays)

        call Timers_start     ("Transport Xrays")
        call xray_traceXrays  ()
        call xray_updateXrays (moveXrays) 
        call Timers_stop      ("Transport Xrays")

        moreXrays = (xray_XrayCount > 0)

        if (moreXrays) then
            moreXrays = any (xray_Xrays (XRAY_BLCK,1:xray_XrayCount) /= real (NONEXISTENT))
        end if

        call MPI_Allreduce (moreXrays,       &
                            activeXrays,     &
                            1,               &
                            MPI_LOGICAL,     &
                            MPI_LOR,         &
                            xray_globalComm, &
                            error            )

     end do

     call Timers_start ("Screen Xrays -> Disk")
     call xray_flushScreenXrays2Disk ()
     call Timers_stop  ("Screen Xrays -> Disk")

     if (xray_printXrays) then
         call xray_printXraysData (detectorsBatchNr, xray_globalMe, timeSimulation, 2)
     end if
!
!
!     ...Check, if some X-ray detectors are still active, in which case we have to
!        create the next set of X-rays, follow them through the domain and record
!        them on the detector screens.
!
!
     activeDetectors = any (      xray_detectors (:) % time2record      <= timeSimulation  &
                            .and. xray_detectors (:) % unprocessedXrays >  0               )

  end do
!
!
!     ...Do some final chores.
!
!
  call xray_closeDetectorFiles ()
  call xray_closeMonitorFile   ()

  call Timers_stop   ("XrayImaging")
  call Logfile_stamp ('Finished Xray Imaging','[Diagnostics]')
!
!
!     ...Done for now!
!
!
  return
end subroutine XrayImaging
