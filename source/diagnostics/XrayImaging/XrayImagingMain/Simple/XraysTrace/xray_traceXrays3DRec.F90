!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XraysTrace/xray_traceXrays3DRec
!!
!! NAME
!!
!!  xray_traceXrays3DRec
!!
!! SYNOPSIS
!!
!!  call xray_traceXrays3DRec ()
!!
!! DESCRIPTION
!!
!!  Processes all X-rays on the collection of blocks on the current processor for
!!  those geometries consisting formally of 3D rectangular grids (cartesian).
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

subroutine xray_traceXrays3DRec ()

  use XrayImaging_data,  ONLY : xray_cellAttenuationCoeffs, &
                                xray_cellBoundary,          &
                                xray_cellEdgesX,            &
                                xray_cellEdgesY,            &
                                xray_cellEdgesZ,            &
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

  use xray_interface,    ONLY : xray_blockData3DRec,       &
                                xray_calculateCellData,    &
                                xray_traceBlockXrays3DRec

  implicit none

#include "constants.h"
#include "Flash.h"
#include "XrayImaging.h"

  logical :: includeGuardCells

  integer :: block, blockID
  integer :: iDimBlock, jDimBlock, kDimBlock
  integer :: imaxBlock, jmaxBlock, kmaxBlock
  integer :: iminBlock, jminBlock, kminBlock
  integer :: numberOfXraysInBlock
  integer :: xrayFirst, xrayLast

  real    :: deltaX,    deltaY,    deltaZ
  real    :: deltaInvX, deltaInvY, deltaInvZ
  real    :: xminBlock, yminBlock, zminBlock
  real    :: xmaxBlock, ymaxBlock, zmaxBlock

  real    :: delta (1:MDIM)

  integer :: blkLimits   (LOW:HIGH,1:MDIM)
  integer :: blkLimitsGC (LOW:HIGH,1:MDIM)
  real    :: bndBox      (LOW:HIGH,1:MDIM)

  real, pointer :: solnData (:,:,:,:)
!
!
!     ...Loop over all blocks containing active X-rays. Get all the data associated
!        with the current block.
!
!
  xrayLast = 0

  do block = 1, xray_XrayBlockIDCount

     blockID = xray_XrayBlockID (block)

     if (blockID < 1) then
         call Driver_abortFlash ("xray_traceXrays3DRec: block ID < 1 encountered! ")
     end if

     call Grid_getDeltas         (blockID, delta)
     call Grid_getBlkBoundBox    (blockID, bndBox)
     call Grid_getBlkPtr         (blockID, solnData, CENTER)
     call Grid_getBlkIndexLimits (blockID, blkLimits, blkLimitsGC, CENTER)

     xminBlock = bndBox (LOW ,IAXIS)
     xmaxBlock = bndBox (HIGH,IAXIS)
     yminBlock = bndBox (LOW ,JAXIS)
     ymaxBlock = bndBox (HIGH,JAXIS)
     zminBlock = bndBox (LOW ,KAXIS)
     zmaxBlock = bndBox (HIGH,KAXIS)

     iminBlock = blkLimits (LOW ,IAXIS)
     imaxBlock = blkLimits (HIGH,IAXIS)
     jminBlock = blkLimits (LOW ,JAXIS)
     jmaxBlock = blkLimits (HIGH,JAXIS)
     kminBlock = blkLimits (LOW ,KAXIS)
     kmaxBlock = blkLimits (HIGH,KAXIS)

     iDimBlock = imaxBlock - iminBlock + 1
     jDimBlock = jmaxBlock - jminBlock + 1
     kDimBlock = kmaxBlock - kminBlock + 1

     allocate (xray_cellEdgesX            (iminBlock:imaxBlock+1))
     allocate (xray_cellEdgesY            (jminBlock:jmaxBlock+1))
     allocate (xray_cellEdgesZ            (kminBlock:kmaxBlock+1))
     allocate (xray_cellBoundary          (iminBlock:imaxBlock , jminBlock:jmaxBlock , kminBlock:kmaxBlock))
     allocate (xray_cellAttenuationCoeffs (iminBlock:imaxBlock , jminBlock:jmaxBlock , kminBlock:kmaxBlock))

     if (xray_recalculateCellData) then
         call xray_calculateCellData (xminBlock, xmaxBlock, iminBlock, imaxBlock, deltaX, xray_cellEdgesX (:))
         call xray_calculateCellData (yminBlock, ymaxBlock, jminBlock, jmaxBlock, deltaY, xray_cellEdgesY (:))
         call xray_calculateCellData (zminBlock, zmaxBlock, kminBlock, kmaxBlock, deltaZ, xray_cellEdgesZ (:))
     else
         deltaX = delta (IAXIS)
         deltaY = delta (JAXIS)
         deltaZ = delta (KAXIS)
         includeGuardCells = .false.
         call Grid_getCellCoords (IAXIS, blockID, FACES,  includeGuardCells, xray_cellEdgesX (:), iDimBlock+1)
         call Grid_getCellCoords (JAXIS, blockID, FACES,  includeGuardCells, xray_cellEdgesY (:), jDimBlock+1)
         call Grid_getCellCoords (KAXIS, blockID, FACES,  includeGuardCells, xray_cellEdgesZ (:), kDimBlock+1)
     end if

     deltaInvX = 1.0 / deltaX
     deltaInvY = 1.0 / deltaY
     deltaInvZ = 1.0 / deltaZ

     call xray_blockData3DRec (iminBlock, imaxBlock, &
                               jminBlock, jmaxBlock, &
                               kminBlock, kmaxBlock, &
                               solnData (:,:,:,:)    )
!
!
!     ...Process all X-rays associated with the current block (threaded version).
!
!
     numberOfXraysInBlock = xray_XrayNumberBlockID (block)

     xrayFirst = xrayLast + 1
     xrayLast  = xrayLast + numberOfXraysInBlock

     !$omp parallel if (xray_threadXrayTrace)        &
     !$omp default (none)                            &
     !$omp shared  (xrayFirst, xrayLast,             &
     !$omp          iminBlock, imaxBlock,            &
     !$omp          jminBlock, jmaxBlock,            &
     !$omp          kminBlock, kmaxBlock,            &
     !$omp          xminBlock, xmaxBlock,            &
     !$omp          yminBlock, ymaxBlock,            &
     !$omp          zminBlock, zmaxBlock,            &
     !$omp          deltaInvX, deltaInvY, deltaInvZ)

          call xray_traceBlockXrays3DRec (xrayFirst, xrayLast,           &
                                          iminBlock, imaxBlock,          &
                                          jminBlock, jmaxBlock,          &
                                          kminBlock, kmaxBlock,          &
                                          xminBlock, xmaxBlock,          &
                                          yminBlock, ymaxBlock,          &
                                          zminBlock, zmaxBlock,          &
                                          deltaInvX, deltaInvY, deltaInvZ)

     !$omp end parallel
!
!
!     ...Consider next block.
!
!
     deallocate (xray_cellEdgesX)
     deallocate (xray_cellEdgesY)
     deallocate (xray_cellEdgesZ)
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
end subroutine xray_traceXrays3DRec
