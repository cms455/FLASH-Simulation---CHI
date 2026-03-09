!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayImaging_finalize
!!
!! NAME
!!  
!!  XrayImaging_finalize
!!
!! SYNOPSIS
!! 
!!  call XrayImaging_finalize ()
!!
!! DESCRIPTION
!!
!!  Finalizes the XrayImaging unit. Deallocates all arrays and closes all
!!  X-ray imaging detector files.
!!
!! ARGUMENTS
!!
!!***
subroutine XrayImaging_finalize ()

  use XrayImaging_data, ONLY: xray_atomName,                &
                              xray_atomWeight,              &
                              xray_cellAttenuationCoeffs,   &
                              xray_cellBoundary,            &
                              xray_cellEdgesX,              &
                              xray_cellEdgesY,              &
                              xray_cellEdgesZ,              &
                              xray_detectorFilesID,         &
                              xray_detectors,               &
                              xray_mpiScreenXrayType,       &
                              xray_screenXrayBucketCount,   &
                              xray_screenXrayBuckets,       &
                              xray_screenXrayCountOffsets,  &
                              xray_screenXrayCountProcs,    &
                              xray_screenXrays,             &
                              xray_speciesAtomicAvalues,    &
                              xray_speciesAtomicMFractions, &
                              xray_speciesAtomicNFractions, &
                              xray_speciesAtomicZvalues,    &
                              xray_speciesColdOpacities,    &
                              xray_speciesNumberOfAtoms,    &
                              xray_XrayBlockID,             &
                              xray_XrayNumberBlockID,       &
                              xray_Xrays

  use xray_interface,   ONLY: xray_finalizeBiggsLighthill

  implicit none

  integer :: error
!
!
!   ...Deallocate everything that might still be allocated.
!
!
  if (allocated (xray_atomName)                 ) deallocate (xray_atomName)
  if (allocated (xray_atomWeight)               ) deallocate (xray_atomWeight)
  if (allocated (xray_cellAttenuationCoeffs)    ) deallocate (xray_cellAttenuationCoeffs)
  if (allocated (xray_cellBoundary)             ) deallocate (xray_cellBoundary)
  if (allocated (xray_cellEdgesX)               ) deallocate (xray_cellEdgesX)
  if (allocated (xray_cellEdgesY)               ) deallocate (xray_cellEdgesY)
  if (allocated (xray_cellEdgesZ)               ) deallocate (xray_cellEdgesZ)
  if (allocated (xray_detectorFilesID)          ) deallocate (xray_detectorFilesID)
  if (allocated (xray_detectors)                ) deallocate (xray_detectors)
  if (allocated (xray_screenXrayBucketCount)    ) deallocate (xray_screenXrayBucketCount)
  if (allocated (xray_screenXrayBuckets)        ) deallocate (xray_screenXrayBuckets)
  if (allocated (xray_screenXrayCountOffsets)   ) deallocate (xray_screenXrayCountOffsets)
  if (allocated (xray_screenXrayCountProcs)     ) deallocate (xray_screenXrayCountProcs)
  if (allocated (xray_screenXrays)              ) deallocate (xray_screenXrays)
  if (allocated (xray_speciesAtomicAvalues)     ) deallocate (xray_speciesAtomicAvalues)
  if (allocated (xray_speciesAtomicMFractions)  ) deallocate (xray_speciesAtomicMFractions)
  if (allocated (xray_speciesAtomicNFractions)  ) deallocate (xray_speciesAtomicNFractions)
  if (allocated (xray_speciesAtomicZvalues)     ) deallocate (xray_speciesAtomicZvalues)
  if (allocated (xray_speciesColdOpacities)     ) deallocate (xray_speciesColdOpacities)
  if (allocated (xray_speciesNumberOfAtoms)     ) deallocate (xray_speciesNumberOfAtoms)
  if (allocated (xray_XrayBlockID)              ) deallocate (xray_XrayBlockID)
  if (allocated (xray_XrayNumberBlockID)        ) deallocate (xray_XrayNumberBlockID)
  if (allocated (xray_Xrays)                    ) deallocate (xray_Xrays)
!
!
!   ...Finalize the opacity section.
!
!
  call xray_finalizeBiggsLighthill ()
!
!
!   ...Free the MPI datatype handles.
!
!
  call MPI_Type_Free (xray_mpiScreenXrayType, error)
!
!    ...Ready!
!
!  
  return
end subroutine XrayImaging_finalize
