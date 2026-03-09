!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/InteractionRegion/thsc_countIRcells3DRec
!!
!! NAME
!!
!!  thsc_countIRcells3DRec
!!
!! SYNOPSIS
!!
!!  call thsc_countIRcells3DRec (integer, intent (in) :: blockCount,
!!                               integer, intent (in) :: blockList (:))
!!
!! DESCRIPTION
!!
!!  Loop over all blocks on current processor and over all cells in these blocks for those geometries
!!  consisting formally of 3D rectangular grids (cartesian). Identify those cells which have both a
!!  laser beam ray (I) and a detector ray (S) count > 0. These cells belong to the interaction region
!!  (IR) and need to be tagged. Overall maximum counts for I and S rays need to be established.
!!
!! ARGUMENTS
!!
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!
!! NOTES
!!
!!***

subroutine thsc_countIRcells3DRec (blockCount, blockList)

  use ThomsonScattering_data, ONLY : thsc_localIrayCount,     &
                                     thsc_localIRcellCount,   &
                                     thsc_localSrayCount,     &
                                     thsc_maxIRcellIrayCount, &
                                     thsc_maxIRcellSrayCount

  use Driver_interface,       ONLY : Driver_abortFlash

  use Grid_interface,         ONLY : Grid_getBlkIndexLimits, &
                                     Grid_getBlkPtr,         &
                                     Grid_releaseBlkPtr

  implicit none

#include "constants.h"
#include "Flash.h"
#include "ThomsonScattering.h"

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)

  integer :: block, blockID
  integer :: i,j,k
  integer :: imaxBlock, jmaxBlock, kmaxBlock
  integer :: iminBlock, jminBlock, kminBlock
  integer :: nI, nS, nImax, nSmax, nItot, nStot
  integer :: tagIR

  integer :: blkLimits   (LOW:HIGH,1:MDIM)
  integer :: blkLimitsGC (LOW:HIGH,1:MDIM)

  real, pointer :: solnData (:,:,:,:)
!
!
!     ...Loop over all blocks containing active rays. Get all the data associated
!        with the current block.
!
!
  tagIR = 0
  nImax = 0
  nSmax = 0
  nItot = 0
  nStot = 0

  do block = 1, blockCount

     blockID = blockList (block)

     if (blockID < 1) then
         call Driver_abortFlash ("thsc_countIRcells3DRec: block ID < 1 encountered! ")
     end if

     call Grid_getBlkPtr         (blockID, solnData, CENTER)
     call Grid_getBlkIndexLimits (blockID, blkLimits, blkLimitsGC, CENTER)

     iminBlock = blkLimits (LOW ,IAXIS)
     imaxBlock = blkLimits (HIGH,IAXIS)
     jminBlock = blkLimits (LOW ,JAXIS)
     jmaxBlock = blkLimits (HIGH,JAXIS)
     kminBlock = blkLimits (LOW ,KAXIS)
     kmaxBlock = blkLimits (HIGH,KAXIS)

     do k = kminBlock, kmaxBlock
        do j = jminBlock, jmaxBlock
           do i = iminBlock, imaxBlock

              nI = solnData (ICNT_VAR,i,j,k)
              nS = solnData (SCNT_VAR,i,j,k)

              nItot = nItot + nI
              nStot = nStot + nS

              if (nI > 0 .and. nS > 0) then
                  tagIR = tagIR + 1
                  nImax = max (nI, nImax)
                  nSmax = max (nS, nSmax)
                  solnData (ICNT_VAR,i,j,k) = real (tagIR)
              else
                  solnData (ICNT_VAR,i,j,k) = 0.0
              end if

           end do
        end do
     end do

     call Grid_releaseBlkPtr (blockID, solnData, CENTER)

  end do

  thsc_localIrayCount     = nItot
  thsc_localSrayCount     = nStot
  thsc_localIRcellCount   = tagIR
  thsc_maxIRcellIrayCount = nImax
  thsc_maxIRcellSrayCount = nSmax
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_countIRcells3DRec
