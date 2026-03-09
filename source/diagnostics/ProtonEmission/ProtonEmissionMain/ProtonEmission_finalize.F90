!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonEmission_finalize
!!
!! NAME
!!  
!!  ProtonEmission_finalize
!!
!! SYNOPSIS
!! 
!!  call ProtonEmission_finalize ()
!!
!! DESCRIPTION
!!
!!  Finalizes the ProtonEmission unit. Deallocates all arrays and closes all
!!  proton emission detector files.
!!
!! ARGUMENTS
!!
!!***
subroutine ProtonEmission_finalize ()

  use ProtonEmission_data, ONLY: pem_cellBfield,               &
                                 pem_cellEdgesX,               &
                                 pem_cellEdgesY,               &
                                 pem_cellEdgesZ,               &
                                 pem_cellEfield,               &
                                 pem_detectorFileNames,        &
                                 pem_detectorFileUnits,        &
                                 pem_detectors,                &
                                 pem_emissionBoxes,            &
                                 pem_emissionBuckets,          &
                                 pem_emissionProfileFileName,  &
                                 pem_emissionProfileFileUnit,  &
                                 pem_mpiScreenProtonType,      &
                                 pem_protonBlockID,            &
                                 pem_protonNumberBlockID,      &
                                 pem_protons,                  &
                                 pem_randomNumberSeedArray,    &
                                 pem_screenProtonBucketCount,  &
                                 pem_screenProtonBuckets,      &
                                 pem_screenProtonCountOffsets, &
                                 pem_screenProtonCountProcs,   &
                                 pem_screenProtons

  use pem_interface,      ONLY : pem_closeDetectorFiles,  &
                                 pem_statisticalFinalize

  implicit none

  logical :: fileOpen
  integer :: error
!
!
!   ...Before deallocating all arrays we need to close all detector files, since
!      this can only be done using some array info.
!
!
  call pem_closeDetectorFiles ()
!
!
!   ...Deallocate everything that might still be allocated.
!
!
  if (allocated (pem_cellBfield)                 ) deallocate (pem_cellBfield)
  if (allocated (pem_cellEdgesX)                 ) deallocate (pem_cellEdgesX)
  if (allocated (pem_cellEdgesY)                 ) deallocate (pem_cellEdgesY)
  if (allocated (pem_cellEdgesZ)                 ) deallocate (pem_cellEdgesZ)
  if (allocated (pem_cellEfield)                 ) deallocate (pem_cellEfield)
  if (allocated (pem_detectorFileNames)          ) deallocate (pem_detectorFileNames)
  if (allocated (pem_detectorFileUnits)          ) deallocate (pem_detectorFileUnits)
  if (allocated (pem_detectors)                  ) deallocate (pem_detectors)
  if (allocated (pem_emissionBoxes)              ) deallocate (pem_emissionBoxes)
  if (allocated (pem_emissionBuckets)            ) deallocate (pem_emissionBuckets)
  if (allocated (pem_protonBlockID)              ) deallocate (pem_protonBlockID)
  if (allocated (pem_protonNumberBlockID)        ) deallocate (pem_protonNumberBlockID)
  if (allocated (pem_protons)                    ) deallocate (pem_protons)
  if (allocated (pem_screenProtonBucketCount)    ) deallocate (pem_screenProtonBucketCount)
  if (allocated (pem_screenProtonBuckets)        ) deallocate (pem_screenProtonBuckets)
  if (allocated (pem_screenProtonCountOffsets)   ) deallocate (pem_screenProtonCountOffsets)
  if (allocated (pem_screenProtonCountProcs)     ) deallocate (pem_screenProtonCountProcs)
  if (allocated (pem_screenProtons)              ) deallocate (pem_screenProtons)
!
!
!   ...Close the emission profile printout file (if open).
!
!
  inquire (unit   = pem_emissionProfileFileUnit, &
           name   = pem_emissionProfileFileName, &
           opened = fileOpen                     )

  if (fileOpen) then
      close (pem_emissionProfileFileUnit)
  end if
!
!
!   ...Finalize the statistical environment.
!
!
  call pem_statisticalFinalize ()
!
!
!   ...Free the screen proton datatype handle.
!
!
  call MPI_Type_Free (pem_mpiScreenProtonType, error)
!
!
!    ...Ready!
!
!  
  return
end subroutine ProtonEmission_finalize
