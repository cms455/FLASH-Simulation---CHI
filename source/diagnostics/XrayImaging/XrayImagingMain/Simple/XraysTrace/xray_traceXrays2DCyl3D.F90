!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XraysTrace/xray_traceXrays2DCyl3D
!!
!! NAME
!!
!!  xray_traceXrays2DCyl3D
!!
!! SYNOPSIS
!!
!!  call xray_traceXrays2DCyl3D ()
!!
!! DESCRIPTION
!!
!!  Processes all 3D X-rays through all 2D cylindrical blocks on the current processor.
!!  On exit, each X-ray has either:
!!
!!            i)  reached a different (yet unknown) block
!!           ii)  has reached the domain boundary and exited
!!
!!  Each X-ray will have accumulated the collective attenuation exponent sum
!!  corresponding to the current processor.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!  The use of threading is possible for tracing the X-rays through each block.
!!
!!***

subroutine xray_traceXrays2DCyl3D ()

  use XrayImaging_data,  ONLY : xray_cellAttenuationCoeffs, &
                                xray_cellBoundary,          &
                                xray_cellEdgesX,            &
                                xray_cellEdgesY,            &
                                xray_recalculateCellData,   &
                                xray_threadXrayTrace,       &
                                xray_XrayBlockID,           &
                                xray_XrayBlockIDCount,      &
                                xray_XrayNumberBlockID

  use Driver_interface,  ONLY : Driver_abortFlash

  use Grid_interface,    ONLY : Grid_getBlkBoundBox,    &
                                Grid_getBlkIndexLimits, &
                                Grid_getBlkPtr,         &
                                Grid_getCellCoords,     &
                                Grid_getDeltas,         &
                                Grid_releaseBlkPtr

  use xray_interface,    ONLY : xray_blockData2DRec,        &
                                xray_calculateCellData,     &
                                xray_traceBlockXrays2DCyl3D

  implicit none

#include "constants.h"
#include "Flash.h"
#include "XrayImaging.h"

  logical :: includeGuardCells

  integer :: block, blockID
  integer :: iDimBlock, jDimBlock
  integer :: imaxBlock, jmaxBlock
  integer :: iminBlock, jminBlock
  integer :: numberOfXraysInBlock
  integer :: xrayFirst, xrayLast

  real    :: deltaR,    deltaZ
  real    :: deltaInvR, deltaInvZ
  real    :: rminBlock, zminBlock
  real    :: rmaxBlock, zmaxBlock

  real    :: delta (1:MDIM)

  integer :: blkLimits   (LOW:HIGH,1:MDIM)
  integer :: blkLimitsGC (LOW:HIGH,1:MDIM)
  real    :: bndBox      (LOW:HIGH,1:MDIM)

  real, pointer :: solnData (:,:,:,:)
!
!
!     ...Loop over all blocks  containing active X-rays. Get all the data associated
!        with the current block.
!
!
  xrayLast = 0

  do block = 1, xray_XrayBlockIDCount

     blockID = xray_XrayBlockID (block)

     if (blockID < 1) then
         call Driver_abortFlash ("xray_traceXrays2DCyl3D: block ID < 1 encountered! ")
     end if

     call Grid_getDeltas         (blockID, delta)
     call Grid_getBlkBoundBox    (blockID, bndBox)
     call Grid_getBlkPtr         (blockID, solnData, CENTER)
     call Grid_getBlkIndexLimits (blockID, blkLimits, blkLimitsGC, CENTER)

     rminBlock = bndBox (LOW ,IAXIS)
     rmaxBlock = bndBox (HIGH,IAXIS)
     zminBlock = bndBox (LOW ,JAXIS)
     zmaxBlock = bndBox (HIGH,JAXIS)

     iminBlock = blkLimits (LOW ,IAXIS)
     imaxBlock = blkLimits (HIGH,IAXIS)
     jminBlock = blkLimits (LOW ,JAXIS)
     jmaxBlock = blkLimits (HIGH,JAXIS)

     iDimBlock = imaxBlock - iminBlock + 1
     jDimBlock = jmaxBlock - jminBlock + 1

     allocate (xray_cellEdgesX            (iminBlock:imaxBlock+1))
     allocate (xray_cellEdgesY            (jminBlock:jmaxBlock+1))
     allocate (xray_cellBoundary          (iminBlock:imaxBlock , jminBlock:jmaxBlock , 1:1))
     allocate (xray_cellAttenuationCoeffs (iminBlock:imaxBlock , jminBlock:jmaxBlock , 1:1))

     if (xray_recalculateCellData) then
         call xray_calculateCellData (rminBlock, rmaxBlock, iminBlock, imaxBlock, deltaR, xray_cellEdgesX (:))
         call xray_calculateCellData (zminBlock, zmaxBlock, jminBlock, jmaxBlock, deltaZ, xray_cellEdgesY (:))
     else
         deltaR = delta (IAXIS)
         deltaZ = delta (JAXIS)
         includeGuardCells = .false.
         call Grid_getCellCoords (IAXIS, blockID, FACES,  includeGuardCells, xray_cellEdgesX (:), iDimBlock+1)
         call Grid_getCellCoords (JAXIS, blockID, FACES,  includeGuardCells, xray_cellEdgesY (:), jDimBlock+1)
     end if

     deltaInvR = 1.0 / deltaR
     deltaInvZ = 1.0 / deltaZ

     call xray_blockData2DRec (iminBlock, imaxBlock, &
                               jminBlock, jmaxBlock, &
                               solnData (:,:,:,1)    )
!
!
!     ...Process all X-rays associated with the current block (threaded version).
!
!
     numberOfXraysInBlock = xray_XrayNumberBlockID (block)

     xrayFirst = xrayLast + 1
     xrayLast  = xrayLast + numberOfXraysInBlock

     !$omp parallel if (xray_threadXrayTrace) &
     !$omp default (none)                     &
     !$omp shared  (xrayFirst, xrayLast,      &
     !$omp          iminBlock, imaxBlock,     &
     !$omp          jminBlock, jmaxBlock,     &
     !$omp          rminBlock, rmaxBlock,     &
     !$omp          zminBlock, zmaxBlock,     &
     !$omp          deltaInvR, deltaInvZ      )

          call xray_traceBlockXrays2DCyl3D (xrayFirst, xrayLast,  &
                                            iminBlock, imaxBlock, &
                                            jminBlock, jmaxBlock, &
                                            rminBlock, rmaxBlock, &
                                            zminBlock, zmaxBlock, &
                                            deltaInvR, deltaInvZ  )

     !$omp end parallel
!
!
!     ...Consider next block.
!
!
     deallocate (xray_cellEdgesX)
     deallocate (xray_cellEdgesY)
     deallocate (xray_cellBoundary)
     deallocate (xray_cellAttenuationCoeffs)

     call Grid_releaseBlkPtr (blockID, solnData, CENTER)

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine xray_traceXrays2DCyl3D
