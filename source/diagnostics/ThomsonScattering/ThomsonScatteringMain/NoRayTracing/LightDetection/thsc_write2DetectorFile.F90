!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LightDetection/thsc_write2DetectorFile
!!
!! NAME
!!
!!  thsc_write2DetectorFile
!!
!! SYNOPSIS
!!
!!  call thsc_write2DetectorFile (integer (in) :: detector,
!!                                integer (in) :: recordCount,
!!                                integer (in) :: bucketCount,
!!                                real (INOUT) :: bucket (:,:))
!!
!! DESCRIPTION
!!
!!  Writes a bucket of screen protons to the appropriate detector file on disk. The file is
!!  already open and the screen protons data is appended. Only the master processor writes
!!  out the bucket.
!!
!! ARGUMENTS
!!
!!  detector      : The detector number
!!  recordCount   : Number of records in bucket (up to 6: screen [x,y] pairs + 4 diagnostics)
!!  bucketCount   : Number of elements in bucket
!!  bucket        : The bucket containing all the elements.
!!
!!***

subroutine thsc_write2DetectorFile (detector, recordCount, bucketCount, bucket)

  use Driver_interface,    ONLY : Driver_abortFlash

  use ThomsonScattering_data, ONLY : thsc_detectorFilesID,       &
                                  thsc_detectorWriteAnglesInDeg, & 
                                  thsc_detectorWriteTempInKeV  , & 
                                  thsc_detectedRayDiagnostics,   &
                                  thsc_numberOfDiagnostics,   &
                                  thsc_detectorLNwriteFormat, &
                                  thsc_rad2degrees,           &
                                  thsc_kelvin2keV,            &
                                  thsc_globalMe

  implicit none

#include "constants.h"
#include "ThomsonScattering.h"
#include "Flash.h"

  integer, intent (in) :: detector
  integer, intent (in) :: recordCount
  integer, intent (in) :: bucketCount
  real,    intent (INOUT) :: bucket (1:recordCount,1:bucketCount)

  integer :: fileUnit
  integer :: i
  integer :: j, nComp, baseAttrCount

  
  if (thsc_detectedRayDiagnostics) then
     baseAttrCount = DETECTOR_ATTRCOUNT0+thsc_numberOfDiagnostics
  else
     baseAttrCount = DETECTOR_ATTRCOUNT0
  end if
!
!
!   ...Write out the buckets only on the master processor.
!
!
  if (thsc_detectorWriteAnglesInDeg) then
     do i=1,bucketCount
        bucket(DETECTOR_SA   ,i) = bucket(DETECTOR_SA   ,i) * thsc_rad2degrees
        bucket(DETECTOR_GAMMA,i) = bucket(DETECTOR_GAMMA,i) * thsc_rad2degrees
        if (thsc_detectedRayDiagnostics) then
           bucket(DETECTOR_DPHI  ,i) = bucket(DETECTOR_DPHI  ,i) * thsc_rad2degrees
           bucket(DETECTOR_FARRO1,i) = bucket(DETECTOR_FARRO1,i) * thsc_rad2degrees
           bucket(DETECTOR_FARRO2,i) = bucket(DETECTOR_FARRO2,i) * thsc_rad2degrees
           bucket(DETECTOR_DPHIOUT,i) = bucket(DETECTOR_DPHIOUT,i) * thsc_rad2degrees
        end if
     end do
  end if

  if (thsc_detectorWriteTempInKeV) then
     do i=1,bucketCount
        bucket(DETECTOR_TELE ,i) = bucket(DETECTOR_TELE ,i) * thsc_kelvin2keV
        bucket(DETECTOR_TION ,i) = bucket(DETECTOR_TION ,i) * thsc_kelvin2keV
     end do
  end if


  if (thsc_globalMe == MASTER_PE) then
      fileUnit = thsc_detectorFilesID (detector)
      do i=1,bucketCount
         nComp = bucket (DETECTOR_NATOM,i)
         do j = nComp,2,-1
            if (bucket(baseAttrCount+3*j,i) < 1.e-5) then
               nComp = j-1
            else
               EXIT
            end if
         end do
         bucket (DETECTOR_NATOM,i) = real(nComp)
         write (fileUnit, thsc_detectorLNwriteFormat) &
              (bucket (1:baseAttrCount+3*nComp,i))
      end do
  end if
!
!
!    ...Ready!
!
!
  return
end subroutine thsc_write2DetectorFile
