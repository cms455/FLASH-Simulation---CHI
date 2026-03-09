!!****if* source/diagnostics/XrayImaging/localAPI/Direct/xray_write2DetectorFile
!!
!! NAME
!!
!!  xray_write2DetectorFile
!!
!! SYNOPSIS
!!
!!  call xray_write2DetectorFile (integer, intent (in) :: detector,
!!                                integer, intent (in) :: recordCount,
!!                                integer, intent (in) :: bucketCount,
!!                                real,    intent (in) :: bucket (:,:))
!!
!! DESCRIPTION
!!
!!  Writes a bucket of screen X-rays to the appropriate detector file on disk. The file is
!!  already open and the screen X-rays data is appended. Only the master processor writes
!!  out the bucket.
!!
!! ARGUMENTS
!!
!!  detector      : The detector number
!!  recordCount   : Number of records in bucket (3: screen [x,y] pairs + Intensity)
!!  bucketCount   : Number of elements in bucket
!!  bucket        : The bucket containing all the elements.
!!
!!***

subroutine xray_write2DetectorFile (detector, recordCount, bucketCount, bucket)

  implicit none

  integer, intent (in) :: detector
  integer, intent (in) :: recordCount
  integer, intent (in) :: bucketCount
  real,    intent (in) :: bucket (1:recordCount,1:bucketCount)

  return
end subroutine xray_write2DetectorFile
