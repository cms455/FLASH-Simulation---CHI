!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonUtilities/pem_flushScreenProtons2Disk
!!
!! NAME
!!
!!  pem_flushScreenProtons2Disk
!!
!! SYNOPSIS
!!
!!  call pem_flushScreenProtons2Disk ()
!!
!! DESCRIPTION
!!
!!  When calling this routine, the emission screen protons accumulated by each processor are
!!  all send to the master processor and processed for writing out to disk. The following
!!  steps are performed:
!!
!!     1) Gather at the master processor the info of how many screen protons each
!!        processor currently has. Calculate the offsets to prepare for storage
!!        of the screen protons on the master processor.
!!
!!     2) Gather all the screen protons on the master processor. The screen protons
!!        on the master remain in position, the others are appended according to the
!!        offsets calculated previously.
!!
!!     3) On the master processor, sort the collection of all screen protons into
!!        buckets according to their detector number. There are as many buckets
!!        as are screen detectors. If a bucket is full, trigger writing to disk to
!!        the assigned detector printout file.
!!
!!     4) Once all screen protons have been processed and all buckets have been emptied,
!!        reset the screen proton counter to 0 on all processors and reset the bucket
!!        counters on the master processor to 0 as well.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!  The routine has been designed in such a way that it can be called multiple times
!!  during a proton emission simulation. The screen protons written out will be simply
!!  appended to the existing printout detector files.
!!
!!***

subroutine pem_flushScreenProtons2Disk ()

  use ProtonEmission_data,  ONLY : pem_detectors,                &
                                   pem_globalComm,               &
                                   pem_globalMe,                 &
                                   pem_globalNumProcs,           &
                                   pem_maxProtonCount,           &
                                   pem_mpiScreenProtonType,      &
                                   pem_numberOfDetectors,        &
                                   pem_screenProtonBuckets,      &
                                   pem_screenProtonBucketCount,  &
                                   pem_screenProtonBucketSize,   &
                                   pem_screenProtonCount,        &
                                   pem_screenProtonCountOffsets, &
                                   pem_screenProtonCountProcs,   &
                                   pem_screenProtonRecordCount,  &
                                   pem_screenProtons
  
  use Driver_interface,     ONLY : Driver_abortFlash

  use pem_interface,        ONLY : pem_write2DetectorFile

#include "Flash_mpi_implicitNone.fh"

#include "Flash.h"
#include "constants.h"
#include "ProtonEmission.h"


  integer :: bucketCount
  integer :: detector
  integer :: error
  integer :: offset
  integer :: proton
  integer :: rank
  integer :: recordCount

  real    :: xScreen, yScreen
!
!
!     ...Gather the number of screen protons from all processors at the master processor.
!
!
  call MPI_Gather (pem_screenProtonCount,        &       ! this is being sent from rank i process
                   1,                            &       ! how many elements ?
                   MPI_INTEGER,                  &       ! type of elements sent
                   pem_screenProtonCountProcs,   &       ! stored into i-th array element on master only
                   1,                            &       ! number of elements stored (master)
                   MPI_INTEGER,                  &       ! type of elements stored (master)
                   MASTER_PE,                    &       ! rank of master
                   pem_globalComm,               &       ! communicator handle
                   error                         )       ! error handle
!
!
!     ...Calculate the offsets on the master only. The offset for the master is set
!        as zero, as we do not want to move screen protons on the master. Check, if
!        the total number of expected screen protons does not exceed the maximum
!        declared storage.
!
!        Next gather all screen protons from all processors on the master processor.
!        The master at this point has already the offset info for each processor.
!        Do not move screen protons on the master.
!
!
  if (pem_globalMe == MASTER_PE) then

      pem_screenProtonCountOffsets (MASTER_PE) = 0

      offset = pem_screenProtonCountProcs (MASTER_PE)

      do rank = 0,MASTER_PE-1
         pem_screenProtonCountOffsets (rank) = offset
         offset = offset + pem_screenProtonCountProcs (rank)
      end do

      do rank = MASTER_PE+1,pem_globalNumProcs-1
         pem_screenProtonCountOffsets (rank) = offset
         offset = offset + pem_screenProtonCountProcs (rank)
      end do

      pem_screenProtonCount = offset   ! this is the new final (total) screen proton count on the master

      if (pem_screenProtonCount > pem_maxProtonCount) then
          call Driver_abortFlash ('[pem_flushScreenProtons2Disk] ERROR: # of screen protons > storage size')
      end if

      call MPI_Gatherv (MPI_IN_PLACE,                  &      ! do not move screen protons on master
                        pem_screenProtonCount,         &      ! irrelevant
                        pem_mpiScreenProtonType,       &      ! irrelevant
                        pem_screenProtons,             &      ! stored into array on master only
                        pem_screenProtonCountProcs,    &      ! number of elements stored (master)
                        pem_screenProtonCountOffsets,  &      ! where elements are stored (master)
                        pem_mpiScreenProtonType,       &      ! type of elements stored (master)
                        MASTER_PE,                     &      ! rank of master
                        pem_globalComm,                &      ! communicator handle
                        error                          )      ! error handle
  else

      call MPI_Gatherv (pem_screenProtons,             &      ! this is being sent from rank i process
                        pem_screenProtonCount,         &      ! how many elements ?
                        pem_mpiScreenProtonType,       &      ! type of elements sent
                        pem_screenProtons,             &      ! stored into array on master only
                        pem_screenProtonCountProcs,    &      ! number of elements stored (master)
                        pem_screenProtonCountOffsets,  &      ! where elements are stored (master)
                        pem_mpiScreenProtonType,       &      ! type of elements stored (master)
                        MASTER_PE,                     &      ! rank of master
                        pem_globalComm,                &      ! communicator handle
                        error                          )      ! error handle
  end if
!
!
!     ...Process all screen protons on the master processor. Distribute (sort) screen protons into
!        their respective buckets and empty them when appropriate. Add the number of screen protons
!        to the respective cumulative detector proton count.
!
!
  if (pem_globalMe == MASTER_PE) then

      pem_screenProtonBucketCount (1:pem_numberOfDetectors) = 0

      recordCount = 2

      if (recordCount /= pem_screenProtonRecordCount) then
          call Driver_abortFlash ('[pem_flushScreenProtons2Disk] ERROR: bad size of screen proton buckets!')
      end if

      do proton = 1,pem_screenProtonCount

         xScreen  = pem_screenProtons (EMSCREEN_POSX,proton)
         yScreen  = pem_screenProtons (EMSCREEN_POSY,proton)
         detector = pem_screenProtons (EMSCREEN_DETC,proton)

         bucketCount = pem_screenProtonBucketCount (detector)
         bucketCount = bucketCount + 1

         pem_screenProtonBuckets (1,bucketCount,detector) = xScreen
         pem_screenProtonBuckets (2,bucketCount,detector) = yScreen

         if (bucketCount == pem_screenProtonBucketSize) then

             call pem_write2DetectorFile (detector,                                                     &
                                          recordCount,                                                  &
                                          bucketCount,                                                  &
                                          pem_screenProtonBuckets (1:recordCount,1:bucketCount,detector))

             pem_screenProtonBucketCount (detector) = 0
             pem_detectors (detector) % protonCount = pem_detectors (detector) % protonCount + real (bucketCount)
         else
             pem_screenProtonBucketCount (detector) = bucketCount
         end if

      end do
!
!
!     ...Empty remaining unfull buckets (if any) and reset screen proton counter on master
!        processor as well.
!
!
      do detector = 1,pem_numberOfDetectors

         bucketCount = pem_screenProtonBucketCount (detector)

         if (bucketCount > 0) then

             call pem_write2DetectorFile (detector,                                                     &
                                          recordCount,                                                  &
                                          bucketCount,                                                  &
                                          pem_screenProtonBuckets (1:recordCount,1:bucketCount,detector))

             pem_screenProtonBucketCount (detector) = 0
             pem_detectors (detector) % protonCount = pem_detectors (detector) % protonCount + real (bucketCount)
         end if

      end do

  end if
!
!
!     ...Reset screen proton counter on all processors.
!
!
  pem_screenProtonCount = 0
!
!
!     ...Ready! 
!
!
  return
end subroutine pem_flushScreenProtons2Disk
