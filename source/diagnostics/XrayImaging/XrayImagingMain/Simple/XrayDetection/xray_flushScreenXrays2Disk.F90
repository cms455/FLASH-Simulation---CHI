!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayDetection/xray_flushScreenXrays2Disk
!!
!! NAME
!!
!!  xray_flushScreenXrays2Disk
!!
!! SYNOPSIS
!!
!!  call xray_flushScreenXrays2Disk ()
!!
!! DESCRIPTION
!!
!!  When calling this routine, the screen X-rays accumulated by each processor are all
!!  send to the master processor and processed for writing out to disk. The following
!!  steps are performed:
!!
!!     1) Gather at the master processor the info of how many screen X-rays each
!!        processor currently has. Calculate the offsets to prepare for storage
!!        of the screen X-rays on the master processor.
!!
!!     2) Gather all the screen X-rays on the master processor. The screen X-rays
!!        on the master remain in position, the others are appended according to the
!!        offsets calculated previously.
!!
!!     3) On the master processor, sort the collection of all screen X-rays into
!!        buckets according to their detector number. There are as many buckets
!!        as are screen detectors. If a bucket is full, trigger writing to disk to
!!        the assigned detector printout file.
!!
!!     4) Once all screen X-rays have been processed and all buckets have been emptied,
!!        reset the screen X-ray counter to 0 on all processors and reset the bucket
!!        counters on the master processor to 0 as well.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!  The routine has been designed in such a way that it can be called multiple times
!!  during a X-ray imaging simulation. The screen X-rays written out will be simply
!!  appended to the existing printout detector files.
!!
!!***

subroutine xray_flushScreenXrays2Disk ()

  use XrayImaging_data,  ONLY : xray_detectorFilesID,        &
                                xray_detectorLNwriteFormat,  &
                                xray_globalComm,             &
                                xray_globalMe,               &
                                xray_globalNumProcs,         &
                                xray_globalScreenXrayCount,  &
                                xray_maxXrayCount,           &
                                xray_monitorFileUnit,        &
                                xray_mpiScreenXrayType,      &
                                xray_numberOfDetectors,      &
                                xray_screenXrayBucketCount,  &
                                xray_screenXrayBuckets,      &
                                xray_screenXrayBucketSize,   &
                                xray_screenXrayCount,        &
                                xray_screenXrayCountOffsets, &
                                xray_screenXrayCountProcs,   &
                                xray_screenXrays
  
  use Driver_interface,  ONLY : Driver_abortFlash

#include "Flash_mpi_implicitNone.fh"

#include "Flash.h"
#include "constants.h"
#include "XrayImaging.h"


  integer :: bucketCount
  integer :: detector
  integer :: error
  integer :: id
  integer :: offset
  integer :: rank
  integer :: xray

  real    :: intensity
  real    :: xScreen, yScreen
!
!
!     ...Gather the number of screen X-rays from all processors at the master processor.
!
!
  call MPI_Gather (xray_screenXrayCount,         &       ! this is being sent from rank i process
                   1,                            &       ! how many elements ?
                   MPI_INTEGER,                  &       ! type of elements sent
                   xray_screenXrayCountProcs,    &       ! stored into i-th array element on master only
                   1,                            &       ! number of elements stored (master)
                   MPI_INTEGER,                  &       ! type of elements stored (master)
                   MASTER_PE,                    &       ! rank of master
                   xray_globalComm,              &       ! communicator handle
                   error                         )       ! error handle
!
!
!     ...Calculate the offsets on the master only. The offset for the master is set
!        as zero, as we do not want to move screen X-rays on the master. Check, if
!        the total number of expected screen X-rays does not exceed the maximum
!        declared storage.
!
!        Next gather all screen X-rays from all processors on the master processor.
!        The master at this point has already the offset info for each processor.
!        Do not move screen X-rays on the master.
!
!
  if (xray_globalMe == MASTER_PE) then

      xray_screenXrayCountOffsets (MASTER_PE) = 0

      offset = xray_screenXrayCountProcs (MASTER_PE)

      do rank = 0,MASTER_PE-1
         xray_screenXrayCountOffsets (rank) = offset
         offset = offset + xray_screenXrayCountProcs (rank)
      end do

      do rank = MASTER_PE+1,xray_globalNumProcs-1
         xray_screenXrayCountOffsets (rank) = offset
         offset = offset + xray_screenXrayCountProcs (rank)
      end do

      xray_globalScreenXrayCount = offset   ! this is the new final (total) screen X-ray count on the master

      if (xray_globalScreenXrayCount > xray_maxXrayCount) then
          call Driver_abortFlash ('[xray_flushScreenXrays2Disk] ERROR: global # of screen X-rays > storage size')
      end if

      call MPI_Gatherv (MPI_IN_PLACE,                 &       ! do not move screen X-rays on master
                        xray_screenXrayCount,         &       ! irrelevant
                        xray_mpiScreenXrayType,       &       ! irrelevant
                        xray_screenXrays,             &       ! stored into array on master only
                        xray_screenXrayCountProcs,    &       ! number of elements stored (master)
                        xray_screenXrayCountOffsets,  &       ! where elements are stored (master)
                        xray_mpiScreenXrayType,       &       ! type of elements stored (master)
                        MASTER_PE,                    &       ! rank of master
                        xray_globalComm,              &       ! communicator handle
                        error                         )       ! error handle

      if (xray_globalScreenXrayCount > 0) then
          write (xray_monitorFileUnit,'(a,i8,a)') ' stored  ',xray_globalScreenXrayCount,' Domain Screen Xrays'
      end if

  else

      call MPI_Gatherv (xray_screenXrays,             &       ! this is being sent from rank i process
                        xray_screenXrayCount,         &       ! how many elements ?
                        xray_mpiScreenXrayType,       &       ! type of elements sent
                        xray_screenXrays,             &       ! stored into array on master only
                        xray_screenXrayCountProcs,    &       ! number of elements stored (master)
                        xray_screenXrayCountOffsets,  &       ! where elements are stored (master)
                        xray_mpiScreenXrayType,       &       ! type of elements stored (master)
                        MASTER_PE,                    &       ! rank of master
                        xray_globalComm,              &       ! communicator handle
                        error                         )       ! error handle
  end if
!
!
!     ...Process all screen X-rays (if any) on the master processor. Distribute (sort) screen X-rays
!        into their respective buckets and empty them when appropriate.
!
!
  if (xray_globalMe == MASTER_PE) then

      if (xray_globalScreenXrayCount == 0) then
          return
      end if

      xray_screenXrayBucketCount (1:xray_numberOfDetectors) = 0

      do xray = 1,xray_globalScreenXrayCount

         xScreen   = xray_screenXrays (SCREEN_POSX,xray)
         yScreen   = xray_screenXrays (SCREEN_POSY,xray)
         intensity = xray_screenXrays (SCREEN_INTY,xray)
         detector  = xray_screenXrays (SCREEN_DETC,xray)

         bucketCount = xray_screenXrayBucketCount (detector)
         bucketCount = bucketCount + 1

         xray_screenXrayBuckets (1,bucketCount,detector) = xScreen
         xray_screenXrayBuckets (2,bucketCount,detector) = yScreen
         xray_screenXrayBuckets (3,bucketCount,detector) = intensity

         if (bucketCount == xray_screenXrayBucketSize) then
             id = xray_detectorFilesID (detector)
             write (id, xray_detectorLNwriteFormat) (xray_screenXrayBuckets (1:3,1:bucketCount,detector))
             xray_screenXrayBucketCount (detector) = 0
         else
             xray_screenXrayBucketCount (detector) = bucketCount
         end if

      end do
!
!
!     ...Empty remaining unfull buckets (if any).
!
!
      do detector = 1,xray_numberOfDetectors

         bucketCount = xray_screenXrayBucketCount (detector)

         if (bucketCount > 0) then
             id = xray_detectorFilesID (detector)
             write (id, xray_detectorLNwriteFormat) (xray_screenXrayBuckets (1:3,1:bucketCount,detector))
             xray_screenXrayBucketCount (detector) = 0
         end if

      end do

      write (xray_monitorFileUnit,'(a,i8,a)') ' flushed ',xray_globalScreenXrayCount, &
                                              ' Domain Screen Xrays -> Detector Files'

  end if
!
!
!     ...Ready! 
!
!
  return
end subroutine xray_flushScreenXrays2Disk
