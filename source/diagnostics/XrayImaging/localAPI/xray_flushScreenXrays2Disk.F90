!!****if* source/diagnostics/XrayImaging/localAPI/xray_flushScreenXrays2Disk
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

  implicit none

  return
end subroutine xray_flushScreenXrays2Disk
