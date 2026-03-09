!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonEmission
!!
!! NAME
!!
!!  ProtonEmission
!!
!! SYNOPSIS
!!
!!  call ProtonEmission (integer, intent (in) :: blockCount, 
!!                       integer, intent (in) :: blockList (:),
!!                       real,    intent (in) :: timeStep,
!!                       real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Creates protons (emission) inside the domain and records them on detector screen(s).
!!  This is the driver routine for proton emission at a particular time during the
!!  simulation. The domain structure and properties are assumed to remain frozen during
!!  the travel of the protons through the domain.
!!
!!  Currently the protons do not interact with the domain, hence no domain update
!!  is necessary.
!!
!!  The code consists of the following basic steps:
!!
!!         1) Create the protons inside the domain
!!         2) Follow the protons motion through the domain
!!         3) Record protons on the detector screen(s)
!!         4) Write each screen proton to the detector file(s)
!!
!! ARGUMENTS
!!
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!  timeStep       : The current time step duration
!!  timeSimulation : The current simulation time
!!
!! NOTES
!!          
!!  The current implementation can handle more than one detector screen. The proton
!!  paths are calculated using classical Newton mechanics and are deflected due to
!!  average electrical and magnetic fields in each cell.
!!
!!***

subroutine ProtonEmission (blockCount, blockList, timeStep, timeSimulation)

  use ProtonEmission_data, ONLY : pem_currentStepNumber,       &
                                  pem_detailedTiming,          &
                                  pem_emissionBuckets,         &
                                  pem_globalComm,              &
                                  pem_globalMe,                &
                                  pem_numberOfEmissionBuckets, &
                                  pem_printProtons,            &
                                  pem_protonCount,             &
                                  pem_protons,                 &
                                  pem_useProtonEmission

  use Logfile_interface,   ONLY : Logfile_stamp

  use Driver_interface,    ONLY : Driver_abortFlash, &
                                  Driver_getNStep

  use Timers_interface,    ONLY : Timers_start, &
                                  Timers_stop

  use pem_interface,       ONLY : pem_closeDetectorFiles,       &
                                  pem_closeEmissionProfileFile, &
                                  pem_createProtons,            &
                                  pem_createProtonTags,         &
                                  pem_flushScreenProtons2Disk,  &
                                  pem_openDetectorFiles,        &
                                  pem_openEmissionProfileFile,  &
                                  pem_printEmissionStamp,       &
                                  pem_printProtonsData,         &
                                  pem_setupEmissionBuckets,     &
                                  pem_traceProtons,             &
                                  pem_updateProtons

#include "Flash_mpi_implicitNone.fh"

#include "constants.h"
#include "Flash.h"
#include "ProtonEmission.h"


  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeStep
  real,    intent (in) :: timeSimulation

  character (len = 4 ) :: emissionNr
  character (len = 32) :: fileLabel

  logical :: activeProtons
  logical :: countOnly
  logical :: emissionIncomplete
  logical :: emissionInitiate
  logical :: moreProtons
  logical :: moveProtons

  integer :: bucket
  integer :: emission
  integer :: error
!
!
!     ...Check, if proton emission is needed at all. If not, return at once.
!
!
  if (.not. pem_useProtonEmission) then
       return
  end if

  call Logfile_stamp   ('Starting Proton Emission ...','[Diagnostics]')
  call Timers_start    ("ProtonEmission")
  call Driver_getNStep (pem_currentStepNumber)

  call pem_openDetectorFiles       ()
  call pem_openEmissionProfileFile ()
!
!
!     ...Initial counting of emitted protons to inquire how to proceed according
!        to the proton memory given. Set up the bundles of emitted protons. Each
!        bundle will be completely processed (emitted, transported and recorded
!        on the detector screen) before the next bundle is considered.
!
!
  countOnly = .true.
  emissionInitiate = .true.
  emissionIncomplete = .true.

  call pem_createProtons (blockCount,       &
                          blockList,        &
                          timeStep,         &
                          countOnly,        &
                          emissionInitiate, &
                          emissionIncomplete)

  if (pem_detailedTiming) call Timers_start ("Setup Emission Buckets")
  call pem_setupEmissionBuckets ()
  if (pem_detailedTiming) call Timers_stop ("Setup Emission Buckets")
!
!
!     ...Create (emit inside domain) all emission protons, one bucket at a time.
!        Each bucket consists either of: 1) a set of processors, whose total emitted
!        protons fit completely into the supplied proton memory or 2) only one
!        processor, whose number of emitted protons exceeds the proton memory suplied
!        and hence must be emitted in several emission steps.
!
!
  emission = 0
  countOnly = .false.

  do bucket = 1, pem_numberOfEmissionBuckets

     emissionInitiate = .true.
     emissionIncomplete = .true.

     do while (emissionIncomplete)

        if (pem_detailedTiming) call Timers_start ("Create Emission Protons")

        if (bucket == pem_emissionBuckets (pem_globalMe)) then

            emission = emission + 1

            write (*,*) ' bucket, emission, proc = ',bucket, emission, pem_globalMe

            call pem_createProtons (blockCount,       &
                                    blockList,        &
                                    timeStep,         &
                                    countOnly,        &
                                    emissionInitiate, &
                                    emissionIncomplete)
        else
            pem_protonCount = 0           ! for the processors not in the present bucket
            emissionIncomplete = .false.  ! the emission must be considered complete
        end if

        call MPI_Allreduce (MPI_IN_PLACE,       &  !
                            emissionIncomplete, &  !
                            1,                  &  ! set emissionIncomplete = .true.
                            MPI_LOGICAL,        &  ! on all processors, if at least
                            MPI_LOR,            &  ! one is equal to .true. on any
                            pem_globalComm,     &  ! processor
                            error               )  !

        moveProtons  = .false.                     ! because proton block ID's are valid at emission

        call pem_updateProtons (moveProtons)       ! these routines must be
        call pem_createProtonTags ()               ! called by all processors

        if (pem_detailedTiming) call Timers_stop ("Create Emission Protons")

        if (pem_printProtons) then
            write (emissionNr,'(I4.4)') emission
            fileLabel = "printProtons_EmissionNr" // emissionNr // "_ProcNr"
            call pem_printProtonsData (fileLabel, pem_globalMe)
        end if
!
!
!     ...Transport the emission protons created through the domain and record them
!        on the detector screens as screen protons.
!
!
        if (pem_detailedTiming) call Timers_start ("Transport Emission Protons")

        moveProtons   = .true.
        activeProtons = .true.

        do while (activeProtons)

           call pem_traceProtons  ()
           call pem_updateProtons (moveProtons)

           moreProtons = (pem_protonCount > 0)

           if (moreProtons) then
               moreProtons = any (pem_protons (EMPROTON_BLCK,1:pem_protonCount) /= real (NONEXISTENT))
           end if

           call MPI_Allreduce (moreProtons,    &
                               activeProtons,  &
                               1,              &
                               MPI_LOGICAL,    &
                               MPI_LOR,        &
                               pem_globalComm, &
                               error           )

        end do

        if (pem_detailedTiming) call Timers_stop ("Transport Emission Protons")
!
!
!     ...Store the collected set of screen protons to disk by writing them out
!        to detector-specific files.
!
!
        if (pem_detailedTiming) call Timers_start ("Emission Screen Protons -> Disk")
        call pem_flushScreenProtons2Disk ()
        if (pem_detailedTiming) call Timers_stop ("Emission Screen Protons -> Disk")

     end do    ! emission incomplete loop
  end do       ! bucket loop

  call Timers_stop ("ProtonEmission")
!
!
!     ...Print out the current emission profile.
!
!
  if (pem_detailedTiming) call Timers_start ("Print Emission Stamp")
  call pem_printEmissionStamp (timeStep, timeSimulation)
  if (pem_detailedTiming) call Timers_stop ("Print Emission Stamp")
!
!
!     ...Close the detector file(s) and the emission profile file to flush out
!        any buffered data.
!
!
  call pem_closeDetectorFiles       ()
  call pem_closeEmissionProfileFile ()

  call Logfile_stamp ('Finished Proton Emission','[Diagnostics]')
!
!
!     ...Done for now!
!
!
  return
end subroutine ProtonEmission
