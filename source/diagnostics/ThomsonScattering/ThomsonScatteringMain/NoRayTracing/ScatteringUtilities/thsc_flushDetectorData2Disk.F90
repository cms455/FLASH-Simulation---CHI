!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/ScatteringUtilities/thsc_flushDetectorData2Disk
!!
!! NAME
!!
!!  thsc_flushDetectorData2Disk
!!
!! SYNOPSIS
!!
!!  call thsc_flushDetectorData2Disk ()
!!
!! DESCRIPTION
!!
!!  When calling this routine, the screen rays accumulated by each processor are all
!!  sent to the master processor and processed for writing out to disk. The following
!!  steps are performed:
!!
!!     1) Gather at the master processor the info of how many screen rays each
!!        processor currently has. Calculate the offsets to prepare for storage
!!        of the screen rays on the master processor.
!!
!!     2) Gather all the screen rays on the master processor. The screen rays
!!        on the master remain in position, the others are appended according to the
!!        offsets calculated previously.
!!
!!     3) On the master processor, sort the collection of all screen rays into
!!        buckets according to their detector number. There are as many buckets
!!        as are screen detectors. If a bucket is full, trigger writing to disk to
!!        the assigned detector printout file.
!!
!!     4) Once all screen rays have been processed and all buckets have been emptied,
!!        reset the screen ray counter to 0 on all processors and reset the bucket
!!        counters on the master processor to 0 as well.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!  The routine has been designed in such a way that it can be called multiple times
!!  during a ray imaging simulation. The screen rays written out will be simply
!!  appended to the existing printout detector files.
!!
!!***

subroutine thsc_flushDetectorData2Disk ()

  use ThomsonScattering_data,  ONLY : thsc_meshComm,               &
                                  thsc_meshMe,                 &
                                  thsc_meshNumProcs,           &
                                  thsc_globalMe,                 &
                                  thsc_maxRayCount,           &
                                  thsc_beams,                   &
                                  thsc_detectors,               &
                                  thsc_detectorAttrCountFull,   &
                                  thsc_mpiDetectedRayType,      &
                                  thsc_numberOfDetectors,        &
                                  thsc_threadThomsonScBlockList, thsc_threadThomsonScWithinBlock,    &
                                  thsc_numberOfDiagnostics,     &
                                  thsc_detectedRayBuckets,      &
                                  thsc_detectedRayBucketCount,  &
                                  thsc_detectedRayBucketSize,   &
                                  thsc_detectedRayCount,        &
                                  thsc_detectedRayCountOffsets, &
                                  thsc_detectedRayCountProcs,   &
                                  thsc_detectedRayDiagnostics,  &
                                  thsc_computeSpectra,          &
                                  thsc_kelvin2keV,              &
                                  thsc_detectedRayRecordCount,  &
                                  thsc_detectedRays
  
  use Driver_interface,    ONLY : Driver_abortFlash, &
                                  Driver_getNStep

  use thsc_interface,      ONLY : thsc_write2DetectorFile, &
                                  thsc_write2SpectrumFile, &
                                  thsc_ThomsonFormFactor

#include "Flash_mpi_implicitNone.fh"

#include "Flash.h"
#include "constants.h"
#include "ThomsonScattering.h"


  integer :: bucketCount
  integer :: detector, beam
  integer :: error
  integer :: offset
  integer :: ray
  integer :: rank
  integer :: recordCount, nComp

  integer,parameter  :: numPol = 2 ! number of polarization angles
  integer            :: npts, nptsMax
  integer            :: baseAttrCount
  integer            :: j
  real, allocatable  :: spectrum(:,:,:)
  real, allocatable  :: formFactor(:)
  real               :: omgL, dphi
  real               :: phiOut
  real               :: factorS, factorP
  real, POINTER      :: omgs(:)

!!$  call Driver_getNStep(nstep)
!!$  thsc_lastDetectorFileStep = nstep

  if (thsc_meshMe .NE. thsc_globalMe) then
     ! In case of mesh replication, skip processing and writing if we are not part of the first mesh.
     thsc_detectedRayCount = 0
     return                     ! Do nothing more!
  end if
!
!
!     ...Gather the number of detected rays from all processors at the master processor.
!
!
  call MPI_Gather (thsc_detectedRayCount,         &       ! this is being sent from rank i process
                   1,                            &       ! how many elements ?
                   MPI_INTEGER,                  &       ! type of elements sent
                   thsc_detectedRayCountProcs,    &       ! stored into i-th array element on master only
                   1,                            &       ! number of elements stored (master)
                   MPI_INTEGER,                  &       ! type of elements stored (master)
                   MASTER_PE,                    &       ! rank of master
                   thsc_meshComm,                &       ! communicator handle
                   error                         )       ! error handle
!
!
!     ...Calculate the offsets on the master only. The offset for the master is set
!        as zero, as we do not want to move detected rays on the master. Check, if
!        the total number of expected rays does not exceed the maximum
!        declared storage.
!
!        Next gather all detected rays from all processors on the master processor.
!        The master at this point has already the offset info for each processor.
!        Do not move detected rays on the master.
!
!

  if (thsc_meshMe == MASTER_PE) then
#ifdef DEBUG_THOMSONSCATTERING
      print*,'thsc_meshMe,thsc_detectedRayCountProcs:',thsc_meshMe,thsc_detectedRayCountProcs
#endif
      thsc_detectedRayCountOffsets (MASTER_PE) = 0

      offset = thsc_detectedRayCountProcs (MASTER_PE)

      do rank = 0,MASTER_PE-1
         thsc_detectedRayCountOffsets (rank) = offset
         offset = offset + thsc_detectedRayCountProcs (rank)
      end do

      do rank = MASTER_PE+1,thsc_meshNumProcs-1
         thsc_detectedRayCountOffsets (rank) = offset
         offset = offset + thsc_detectedRayCountProcs (rank)
      end do

      thsc_detectedRayCount = offset   ! this is the new final (total) detected ray count on the master
      print*,'*** flushing Thomson scattering detector data to disk, thsc_detectedRayCount =', offset,' ...'
      if (thsc_detectedRayCount > thsc_maxRayCount) then
          call Driver_abortFlash ('[thsc_flushDetectorData2Disk] ERROR: # of detected rays > storage size')
      end if

      thsc_detectedRayCountProcs (MASTER_PE) = 0
      call MPI_Gatherv (MPI_IN_PLACE,                 &       ! do not move detected rays on master
                        0                    ,         &       ! send none
                        thsc_mpiDetectedRayType,       &       ! irrelevant
                        thsc_detectedRays,             &       ! stored into array on master only
                        thsc_detectedRayCountProcs,    &       ! number of elements stored (master)
                        thsc_detectedRayCountOffsets,  &       ! where elements are stored (master)
                        thsc_mpiDetectedRayType,       &       ! type of elements stored (master)
                        MASTER_PE,                    &       ! rank of master
                        thsc_meshComm,                &       ! communicator handle
                        error                         )       ! error handle
  else

      call MPI_Gatherv (thsc_detectedRays,             &       ! this is being sent from rank i process
                        thsc_detectedRayCount,         &       ! how many elements ?
                        thsc_mpiDetectedRayType,       &       ! type of elements sent
                        thsc_detectedRays,             &       ! stored into array on master only
                        thsc_detectedRayCountProcs,    &       ! number of elements stored (master)
                        thsc_detectedRayCountOffsets,  &       ! where elements are stored (master)
                        thsc_mpiDetectedRayType,       &       ! type of elements stored (master)
                        MASTER_PE,                    &       ! rank of master
                        thsc_meshComm,                &       ! communicator handle
                        error                         )       ! error handle
  end if

!
!
!     ...Process all detected rays on the master processor. Distribute (sort) rays into
!        their respective buckets and empty them when appropriate.
!
!
  if (thsc_meshMe == MASTER_PE) then

     if (thsc_computeSpectra) then
        nptsMax = maxval(thsc_detectors(1:thsc_numberOfDetectors) % npts)
        allocate(spectrum(nptsMax,numPol,thsc_numberOfDetectors))
        spectrum(:,:,:) = 0.0
     end if

      thsc_detectedRayBucketCount (1:thsc_numberOfDetectors) = 0

      if (thsc_detectedRayDiagnostics) then

          recordCount = thsc_detectorAttrCountFull + thsc_numberOfDiagnostics

          if (recordCount /= thsc_detectedRayRecordCount) then
             print*,'MISMATCH: recordCount=',recordCount,', thsc_detectedRayRecordCount=',thsc_detectedRayRecordCount
             call Driver_abortFlash ('[thsc_flushDetectorData2Disk] ERROR: bad size of detected-ray buckets!')
          end if

          baseAttrCount = DETECTOR_ATTRCOUNT0+thsc_numberOfDiagnostics

          !$omp parallel if (thsc_threadThomsonScBlockList .OR. thsc_threadThomsonScWithinBlock) &
          !$omp default(none) &
          !$omp shared(thsc_threadThomsonScWithinBlock,&
          !$omp thsc_computeSpectra,thsc_detectors,thsc_beams,&
          !$omp thsc_kelvin2keV,&
          !$omp thsc_numberOfDetectors,thsc_detectedRayCount,&
          !$omp thsc_detectedRayBuckets,thsc_detectedRayBucketCount,thsc_detectedRayBucketSize,&
          !$omp thsc_detectedRays,baseAttrCount,recordCount,&
          !$omp spectrum) &
          !$omp private(ray,beam,bucketCount,omgs,omgL,phiOut,npts,formFactor,&
          !$omp factorS,factorP,&
          !$omp j,detector,nComp)
          
!!$          print*,'*** flushing Thomson scattering detector data to disk, thsc_detectedRayCount =',thsc_detectedRayCount,' now.'
          !$omp do
          do ray = 1,thsc_detectedRayCount

             detector = thsc_detectedRays (DETECTOR_DETC,ray)
             beam     = thsc_detectedRays (DETECTOR_BEAM,ray)

             if (detector .LE. 0) CYCLE

             nComp    = real(thsc_detectedRays (DETECTOR_NATOM,ray))

             do j = nComp,2,-1
                if (thsc_detectedRays(DETECTOR_ATTRCOUNT0+thsc_numberOfDiagnostics+3*j,ray) < 1.e-5) then
                   nComp = j-1
                else
                   EXIT
                end if
             end do

             if (thsc_computeSpectra) then
                npts = thsc_detectors(detector) % npts
                allocate(formFactor(npts))
                omgs => thsc_detectors(detector) % omgs
                omgL  = thsc_detectors(detector) % omgL
                phiout  = thsc_detectedRays(DETECTOR_DPHIOUT, ray) + thsc_beams(beam) % dphi
                factorS = sin(phiout)**2
                factorP = cos(phiout)**2
                call thsc_ThomsonFormFactor(npts, nComp, &
                     thsc_detectedRays(DETECTOR_TELE, ray) * thsc_kelvin2keV, &
                     thsc_detectedRays(DETECTOR_TION, ray) * thsc_kelvin2keV, &
                     thsc_detectedRays(baseAttrCount+1:baseAttrCount+3*nComp:3, ray), &
                     thsc_detectedRays(baseAttrCount+2:baseAttrCount+3*nComp:3, ray), &
                     thsc_detectedRays(baseAttrCount+3:baseAttrCount+3*nComp:3, ray), &
                     thsc_detectedRays(DETECTOR_NELE, ray), &
                     thsc_detectedRays(DETECTOR_VPAR, ray), thsc_detectedRays(DETECTOR_VPERP,ray), &
                     thsc_detectedRays(DETECTOR_UD  , ray), &
                     omgs, omgL, &
                     thsc_detectedRays(DETECTOR_SA  , ray), &
                     thsc_detectedRays(DETECTOR_DPHI, ray), &
                     thsc_detectedRays(DETECTOR_GAMMA,ray), &
                     formFactor)

                formFactor(:) = formFactor(:) * thsc_detectors(detector) % dOmega
                formFactor(:) = formFactor(:) * thsc_detectedRays(DETECTOR_POWER,ray)
#ifdef DEBUG_THOMSONSCATTERING
                print*,'FormFactor(:) after power scaling:',formFactor(:)
                print*,'FormFactor(:) with factor{S,P} scaling:',&
                     formFactor(:)*factorS,formFactor(:)*factorP
#endif
                !$omp critical (Update_spectrum)
                spectrum(1:npts,1,detector) = spectrum(1:npts,1,detector) &
                                           + formFactor(:) * factorS
                spectrum(1:npts,2,detector) = spectrum(1:npts,2,detector) &
                                           + formFactor(:) * factorP
                !$omp end critical (Update_spectrum)
                deallocate(formFactor)
             end if

             !$omp critical (Update_buckets)
             bucketCount = thsc_detectedRayBucketCount (detector)
             bucketCount = bucketCount + 1

             thsc_detectedRayBuckets (1:recordCount,bucketCount,detector) = &
                  thsc_detectedRays (DETECTOR_DETC+1:recordCount,ray)
#ifdef DEBUG_THOMSONSCATTERING
             print*,'Bucket put #',bucketCount
#endif


             if (bucketCount == thsc_detectedRayBucketSize) then

                
#ifdef DEBUG_THOMSONSCATTERING
                print*,'Bucket flush of',bucketCount
#endif
                 call thsc_write2DetectorFile (detector,                                                    &
                                             recordCount,                                                 &
                                             bucketCount,                                                 &
                                             thsc_detectedRayBuckets (1:recordCount,1:bucketCount,detector))

                 thsc_detectedRayBucketCount (detector) = 0
             else
                 thsc_detectedRayBucketCount (detector) = bucketCount
             end if
             !$omp end critical (Update_buckets)

          end do
          !$omp end do
          !$omp end parallel
      else

          recordCount = thsc_detectorAttrCountFull

          if (recordCount /= thsc_detectedRayRecordCount) then
             print*,'MISMATCH: recordCount=',recordCount,', thsc_detectedRayRecordCount=',thsc_detectedRayRecordCount
             call Driver_abortFlash ('[thsc_flushDetectorData2Disk] ERROR: bad size of detected-ray buckets!')
          end if

          baseAttrCount = DETECTOR_ATTRCOUNT0

          !$omp parallel if (thsc_threadThomsonScBlockList .OR. thsc_threadThomsonScWithinBlock) &
          !$omp default(none) &
          !$omp shared(thsc_threadThomsonScWithinBlock,&
          !$omp thsc_computeSpectra,thsc_detectors,thsc_beams,&
          !$omp thsc_kelvin2keV,&
          !$omp thsc_numberOfDetectors,thsc_detectedRayCount,&
          !$omp thsc_detectedRayBuckets,thsc_detectedRayBucketCount,thsc_detectedRayBucketSize,&
          !$omp thsc_detectedRays,baseAttrCount,recordCount,&
          !$omp spectrum) &
          !$omp private(ray,beam,bucketCount,omgs,omgL,dphi,npts,formFactor,&
          !$omp factorS,factorP,&
          !$omp j,detector,nComp)
          
          !$omp do
          do ray = 1,thsc_detectedRayCount

             detector = thsc_detectedRays (DETECTOR_DETC,ray)
             beam     = thsc_detectedRays (DETECTOR_BEAM,ray)

             if (detector .LE. 0) CYCLE

             nComp    = real(thsc_detectedRays (DETECTOR_NATOM,ray))

             do j = nComp,2,-1
                if (thsc_detectedRays(DETECTOR_ATTRCOUNT0+thsc_numberOfDiagnostics+3*j,ray) < 1.e-5) then
                   nComp = j-1
                else
                   EXIT
                end if
             end do

             if (thsc_computeSpectra) then
                npts = thsc_detectors(detector) % npts
                allocate(formFactor(npts))
                omgs => thsc_detectors(detector) % omgs
                omgL  = thsc_detectors(detector) % omgL
                dphi  = thsc_detectors(detector) % dphi
                factorS = sin(dphi)**2
                factorP = cos(dphi)**2
                call thsc_ThomsonFormFactor(npts, nComp, &
                     thsc_detectedRays(DETECTOR_TELE, ray) * thsc_kelvin2keV, &
                     thsc_detectedRays(DETECTOR_TION, ray) * thsc_kelvin2keV, &
                     thsc_detectedRays(baseAttrCount+1:baseAttrCount+3*nComp:3, ray), &
                     thsc_detectedRays(baseAttrCount+2:baseAttrCount+3*nComp:3, ray), &
                     thsc_detectedRays(baseAttrCount+3:baseAttrCount+3*nComp:3, ray), &
                     thsc_detectedRays(DETECTOR_NELE, ray), &
                     thsc_detectedRays(DETECTOR_VPAR, ray), thsc_detectedRays(DETECTOR_VPERP,ray), &
                     thsc_detectedRays(DETECTOR_UD  , ray), &
                     omgs, omgL, &
                     thsc_detectedRays(DETECTOR_SA  , ray), &
                     dphi,       &
                     thsc_detectedRays(DETECTOR_GAMMA,ray), &
                     formFactor)

                formFactor(:) = formFactor(:) * thsc_detectors(detector) % dOmega
                formFactor(:) = formFactor(:) * thsc_detectedRays(DETECTOR_POWER,ray)
                !$omp critical (Update_spectrum)
#ifdef DEBUG_THOMSONSCATTERING
                print*,'formFactor(:) after power scaling:',formFactor(:)
                print*,'formFactor(:) with factor{S,P} scaling:',&
                     formFactor(:)*factorS,formFactor(:)*factorP
#endif
                spectrum(1:npts,1,detector) = spectrum(1:npts,1,detector) &
                                           + formFactor(:) * factorS
                spectrum(1:npts,2,detector) = spectrum(1:npts,2,detector) &
                                           + formFactor(:) * factorP
                !$omp end critical (Update_spectrum)
                deallocate(formFactor)
             end if

             !$omp critical (Update_buckets)
             bucketCount = thsc_detectedRayBucketCount (detector)
             bucketCount = bucketCount + 1

             thsc_detectedRayBuckets (1:recordCount,bucketCount,detector) = &
                  thsc_detectedRays (DETECTOR_DETC+1:recordCount,ray)

             if (bucketCount == thsc_detectedRayBucketSize) then

                 call thsc_write2DetectorFile (detector,                                                    &
                                             recordCount,                                                 &
                                             bucketCount,                                                 &
                                             thsc_detectedRayBuckets (1:recordCount,1:bucketCount,detector))

                 thsc_detectedRayBucketCount (detector) = 0
             else
                 thsc_detectedRayBucketCount (detector) = bucketCount
             end if
             !$omp end critical (Update_buckets)

          end do
          !$omp end do
          !$omp end parallel

      end if
!
!
!     ...Empty remaining unfull buckets (if any) and reset detected ray counter on master
!        processor as well.
!
!
      do detector = 1,thsc_numberOfDetectors

         bucketCount = thsc_detectedRayBucketCount (detector)
#ifdef DEBUG_THOMSONSCATTERING
         print*,'Final bucket write of',bucketCount
#endif
         if (bucketCount > 0) then

             call thsc_write2DetectorFile (detector,                                                    &
                                         recordCount,                                                 &
                                         bucketCount,                                                 &
                                         thsc_detectedRayBuckets (1:recordCount,1:bucketCount,detector))

             thsc_detectedRayBucketCount (detector) = 0
         end if
         !$omp critical
         if (thsc_computeSpectra) then
            npts = thsc_detectors(detector) % npts
            omgs => thsc_detectors(detector) % omgs
            call thsc_write2SpectrumFile (detector, npts, numPol, omgs, &
                                          spectrum(1:npts,1:numPol,detector))
         end if
         !$omp end critical
      end do

      if (thsc_computeSpectra) then
         deallocate(spectrum)
      end if

  end if
!
!
!     ...Reset detected ray counter all processors.
!
!
  thsc_detectedRayCount = 0
!
!
!     ...Ready! 
!
!
  return
end subroutine thsc_flushDetectorData2Disk
