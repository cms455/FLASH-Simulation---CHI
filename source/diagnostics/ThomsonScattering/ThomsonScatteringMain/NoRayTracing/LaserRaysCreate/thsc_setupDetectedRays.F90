!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/LaserRaysCreate/thsc_setupDetectedRays
!!
!! NAME
!!
!!  thsc_setupDetectedRays
!!
!! SYNOPSIS
!!
!!  call thsc_setupDetectedRays ()
!!
!! DESCRIPTION
!!
!!  Sets up the detected rays, which means to allocate the needed detected ray array.
!!  The detected rays are used to accumulate rays on the detector(s).
!!  The routine also sets up and commits a mpi type structure corresponding to the
!!  detected rays, which will be used when sending detected rays between processors.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!***

Module thsc_setupDetectedRays_mod

  use ThomsonScattering_data,ONLY : thsc_mpiRayReduceType, &
                                  thsc_mpiRayReduceOp
contains

  subroutine thsc_setupDetectedRays ()

  use ThomsonScattering_data,ONLY : thsc_maxRayCount,      &
                                  thsc_numberOfDiagnostics,  &
                                  thsc_doIntegrate,        &
                                  thsc_mpiDetectedRayType, &
                                  thsc_detectedRays      , &
                                  thsc_detectedRayDiagnostics, &
                                  thsc_detectorAttrCountFull
  
  use thsc_constInterface,      ONLY : RAYSUM_SIZE   , &
                                  RAYSUM_CRITIND, &
                                  RAYSUM_DEPTH  , &
                                  RAYSUM_FARRO  , &
                                  RAYSUM_TIME   , &
                                  RAYSUM_ATIME  , &
                                  RAYSUM_ALEN   , &
                                  RAYSUM_LEN

  use Driver_interface,    ONLY : Driver_abortFlash

# include "Flash_mpi_implicitNone.fh"

#include "ThomsonScattering.h"


  integer :: allAttrCount, error
!
!
!     ...Allocate the detected ray array.
!
!
  if (thsc_detectedRayDiagnostics) then
     allAttrCount = thsc_detectorAttrCountFull + thsc_numberOfDiagnostics
  else
     allAttrCount = thsc_detectorAttrCountFull
  end if

  allocate (thsc_detectedRays (0:allAttrCount,1:thsc_maxRayCount))
!
!
!     ...Create and commit the detected ray mpi type structure.
!
!
  call MPI_Type_Contiguous (1+allAttrCount,                     &
                            FLASH_REAL,                         &
                                        thsc_mpiDetectedRayType, &
                                        error                   )

  call MPI_Type_Commit (thsc_mpiDetectedRayType, error)
!
!
!     ...Create and commit the ray summary mpi type for integration.
!
!
  if (thsc_doIntegrate) then
     call MPI_Type_Contiguous (RAYSUM_SIZE,                     &
                               FLASH_REAL,                         &
                               thsc_mpiRayReduceType, &
                               error                   )

     call MPI_Type_Commit (thsc_mpiRayReduceType, error)


     call MPI_Op_Create (myfunc, .TRUE., thsc_mpiRayReduceOp, error)

  end if
!
!
!     ...Ready!
!
!
  return

  end subroutine thsc_setupDetectedRays

  subroutine myfunc(invec, inoutvec, len, mpitype)
    use Driver_interface,  ONLY : Driver_abortFlash
    use thsc_constInterface,    ONLY : RAYSUM_SIZE   , &
                                  RAYSUM_CRITIND, &
                                  RAYSUM_DEPTH  , &
                                  RAYSUM_FARRO  , &
                                  RAYSUM_TIME   , &
                                  RAYSUM_ATIME  , &
                                  RAYSUM_ALEN   , &
                                  RAYSUM_LEN

#   include "Flash_mpi_implicitNone.fh"

    integer, intent(in)    :: len, mpitype
    real,    intent(in)    :: invec(RAYSUM_SIZE,len)
    real,    intent(INOUT) :: inoutvec(RAYSUM_SIZE,len)

    if (mpitype .NE. thsc_mpiRayReduceType) then
       call Driver_abortFlash('Wrong MPI datatype for RayReduce operation!')
    else
       
       inoutvec(RAYSUM_CRITIND,:) = &
            min(inoutvec(RAYSUM_CRITIND,:),invec(RAYSUM_CRITIND,:))
       
       inoutvec(RAYSUM_CRITIND+1:RAYSUM_SIZE,:) = &
            inoutvec(RAYSUM_CRITIND+1:RAYSUM_SIZE,:) + invec(RAYSUM_CRITIND+1:RAYSUM_SIZE,:)

    end if
  end subroutine myfunc
end Module thsc_setupDetectedRays_mod
