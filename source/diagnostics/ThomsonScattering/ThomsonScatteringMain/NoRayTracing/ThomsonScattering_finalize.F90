!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/ThomsonScattering_finalize
!!
!! NAME
!!  
!!  ThomsonScattering_finalize
!!
!! SYNOPSIS
!! 
!!  call ThomsonScattering_finalize ()
!!
!! DESCRIPTION
!!
!!  Finalizes the ThomsonScattering unit. Deallocates all arrays and closes all
!!  Thomson scattering detector files.
!!
!! ARGUMENTS
!!
!!***
subroutine ThomsonScattering_finalize ()

  use ThomsonScattering_data, ONLY: thsc_beams,                    &
!!$                                thsc_cellBfield,               &
!!$                                thsc_cellEdgesX,               &
!!$                                thsc_cellEdgesY,               &
!!$                                thsc_cellEdgesZ,               &
!!$                                thsc_cellEfield,               &
                                thsc_detectorFilesID,          &
                                thsc_spectrumFilesID,          &
                                thsc_detectors,                &
                                thsc_numberOfDetectors,        &
                                thsc_mpiDetectedRayType,       &
                                thsc_doIntegrate,              &
                                thsc_mpiRayReduceType,         &
                                thsc_mpiRayReduceOp,           &
                                thsc_detectedRayBucketCount,  &
                                thsc_detectedRayBuckets,      &
                                thsc_detectedRayCountOffsets, &
                                thsc_detectedRayCountProcs,   &
                                thsc_detectedRays,            &
                                thsc_beamAccuPower,           &
                                thsc_beamMeasuredPower,       &
                                thsc_beamPowerRescale

# include "Flash_mpi_implicitNone.fh"

  integer :: detector, error
!
!
!   ...Deallocate everything that might still be allocated.
!
!
  if (allocated (thsc_beams)                      ) deallocate (thsc_beams)
  if (allocated (thsc_beamAccuPower)              ) deallocate (thsc_beamAccuPower)
  if (allocated (thsc_beamMeasuredPower)          ) deallocate (thsc_beamMeasuredPower)
  if (allocated (thsc_beamPowerRescale)           ) deallocate (thsc_beamPowerRescale)
!!$  if (allocated (thsc_cellBfield)                 ) deallocate (thsc_cellBfield)
!!$  if (allocated (thsc_cellEdgesX)                 ) deallocate (thsc_cellEdgesX)
!!$  if (allocated (thsc_cellEdgesY)                 ) deallocate (thsc_cellEdgesY)
!!$  if (allocated (thsc_cellEdgesZ)                 ) deallocate (thsc_cellEdgesZ)
!!$  if (allocated (thsc_cellEfield)                 ) deallocate (thsc_cellEfield)
  if (allocated (thsc_detectorFilesID)            ) deallocate (thsc_detectorFilesID)
  if (allocated (thsc_spectrumFilesID)            ) deallocate (thsc_spectrumFilesID)
  if (allocated (thsc_detectors)      ) then
     do detector = 1, thsc_numberOfDetectors
        if (associated(thsc_detectors(detector) % omgs)) deallocate(thsc_detectors(detector) % omgs)
     end do
     deallocate (thsc_detectors)
  end if
  if (allocated (thsc_detectedRayBucketCount)    ) deallocate (thsc_detectedRayBucketCount)
  if (allocated (thsc_detectedRayBuckets)        ) deallocate (thsc_detectedRayBuckets)
  if (allocated (thsc_detectedRayCountOffsets)   ) deallocate (thsc_detectedRayCountOffsets)
  if (allocated (thsc_detectedRayCountProcs)     ) deallocate (thsc_detectedRayCountProcs)
  if (allocated (thsc_detectedRays)              ) deallocate (thsc_detectedRays)
!
!
!   ...Free the detected ray datatype handle.
!
!
  call MPI_Type_Free (thsc_mpiDetectedRayType, error)


  if (thsc_doIntegrate) then
     call MPI_Type_Free (thsc_mpiRayReduceType, error)
     call MPI_Op_Free (thsc_mpiRayReduceOp, error)
  end if
!
!
!    ...Ready!
!
!  
  return
end subroutine ThomsonScattering_finalize
