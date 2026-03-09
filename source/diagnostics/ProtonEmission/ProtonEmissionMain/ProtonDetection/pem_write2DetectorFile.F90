!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonDetection/pem_write2DetectorFile
!!
!! NAME
!!
!!  pem_write2DetectorFile
!!
!! SYNOPSIS
!!
!!  call pem_write2DetectorFile (integer, intent (in) :: detector,
!!                               integer, intent (in) :: recordCount,
!!                               integer, intent (in) :: bucketCount,
!!                               real,    intent (in) :: bucket (:,:))
!!
!! DESCRIPTION
!!
!!  Writes a bucket of emission screen protons to the appropriate detector file on disk.
!!  The file is already open and the screen protons data is appended. Only the master
!!  processor writes out the bucket.
!!
!! ARGUMENTS
!!
!!  detector      : The detector number
!!  recordCount   : Number of records in bucket (2 only: screen [x,y] pairs)
!!  bucketCount   : Number of elements in bucket
!!  bucket        : The bucket containing all the elements.
!!
!!***

subroutine pem_write2DetectorFile (detector, recordCount, bucketCount, bucket)

  use Driver_interface,    ONLY : Driver_abortFlash

  use ProtonEmission_data, ONLY : pem_detectorFileUnits,     &
                                  pem_detectorLNwriteFormat, &
                                  pem_globalMe

  implicit none

#include "constants.h"
#include "ProtonEmission.h"
#include "Flash.h"

  integer, intent (in) :: detector
  integer, intent (in) :: recordCount
  integer, intent (in) :: bucketCount
  real,    intent (in) :: bucket (1:recordCount,1:bucketCount)

  integer :: fileUnit
!
!
!   ...Write out the buckets only on the master processor.
!
!
  if (pem_globalMe == MASTER_PE) then
      fileUnit = pem_detectorFileUnits (detector)
      write (fileUnit, pem_detectorLNwriteFormat) (bucket (1:recordCount,1:bucketCount))
  end if
!
!
!    ...Ready!
!
!
  return
end subroutine pem_write2DetectorFile
