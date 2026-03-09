!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/TraceRays/CellAverage/thsc_traceRays3DRec
!!
!! NAME
!!
!!  thsc_traceRays3DRec
!!
!! SYNOPSIS
!!
!!  call thsc_traceRays3DRec (real    (in) :: timeStep,
!!                            logical (in) :: countRays,
!!                            logical (in) :: deflectRays,
!!                            logical (in) :: powerLossRays,
!!                            logical (in) :: depositEnergy,
!!                            logical (in) :: recordSpectrumRays)
!!
!! DESCRIPTION
!!
!!  Processes all Thomson rays on the collection of blocks on the current processor
!!  for those geometries consisting formally of 3D rectangular grids (cartesian).
!!  On exit, each ray has either:
!!
!!            i)  reached a different (yet unknown) block
!!           ii)  has been absorbed -> is nonexistent
!!          iii)  has reached the domain boundary and exited -> is nonexistent.
!!
!! ARGUMENTS
!!
!!  timeStep           : Current time step
!!  countRays          : if true, the laser (I) / detector (S) rays are counted
!!  deflectedRays      : if true, the laser (I) / detector (S) rays are deflected
!!  powerLossRays      : if true, the laser (I) / detector (S) rays lose power when traversing domain
!!  depositEnergy      : if true, the laser rays deposit their energy in the domain
!!  recordSpectrumRays : if true, the laser and detector spectrum ray properties are recorded
!!
!! NOTES
!!
!!  The use of threading is possible for tracing the rays through each block. 
!!
!!***

subroutine thsc_traceRays3DRec (timeStep,         &
                                countRays,        &
                                deflectRays,      &
                                powerLossRays,    &
                                depositEnergy,    &
                                recordSpectrumRays)

  use ThomsonScattering_data, ONLY : thsc_cellCenters,      &
                                     thsc_cellDensity,      &
                                     thsc_cellEdges,        &
                                     thsc_cellGradNele,     &
                                     thsc_cellGradTele,     &
                                     thsc_cellNele,         &
                                     thsc_cellTele,         &
                                     thsc_cellZbar,         &
                                     thsc_rayBlockID,       &
                                     thsc_rayBlockIDCount,  &
                                     thsc_rayCount,         &
                                     thsc_rayNumberBlockID, &
                                     thsc_threadRayTrace

  use Driver_interface,       ONLY : Driver_abortFlash

  use Grid_interface,         ONLY : Grid_getBlkBC,          &
                                     Grid_getBlkBoundBox,    &
                                     Grid_getBlkIndexLimits, &
                                     Grid_getBlkPtr,         &
                                     Grid_getCellCoords,     &
                                     Grid_getDeltas,         &
                                     Grid_releaseBlkPtr

  use thsc_interface,         ONLY : thsc_blockData3DRec,      &
                                     thsc_traceBlockRays3DRec

  implicit none

#include "constants.h"
#include "Flash.h"
#include "ThomsonScattering.h"

  real,    intent (in) :: timeStep
  logical, intent (in) :: countRays
  logical, intent (in) :: deflectRays
  logical, intent (in) :: powerLossRays
  logical, intent (in) :: depositEnergy
  logical, intent (in) :: recordSpectrumRays

  logical :: blockReflectMinX, blockReflectMaxX
  logical :: blockReflectMinY, blockReflectMaxY
  logical :: blockReflectMinZ, blockReflectMaxZ
  logical :: includeGuardCells
  logical :: notEnoughGuardCells

  integer :: blockID, blockNr
  integer :: iDimGuard, jDimGuard, kDimGuard
  integer :: imaxBlock, jmaxBlock, kmaxBlock
  integer :: imaxData,  jmaxData,  kmaxData
  integer :: imaxDerv,  jmaxDerv,  kmaxDerv
  integer :: imaxGuard, jmaxGuard, kmaxGuard
  integer :: iminBlock, jminBlock, kminBlock
  integer :: iminData,  jminData,  kminData
  integer :: iminDerv,  jminDerv,  kminDerv
  integer :: iminGuard, jminGuard, kminGuard
  integer :: maxDimGuard
  integer :: numberOfRaysInBlock
  integer :: rayFirst, rayLast

  real    :: deltaX,    deltaY,    deltaZ
  real    :: deltaInvX, deltaInvY, deltaInvZ
  real    :: xminBlock, yminBlock, zminBlock
  real    :: xmaxBlock, ymaxBlock, zmaxBlock

  real    :: delta (1:MDIM)

  integer :: blkLimits   (LOW:HIGH,1:MDIM)
  integer :: blkLimitsGC (LOW:HIGH,1:MDIM)
  integer :: faces       (LOW:HIGH,1:MDIM)
  real    :: bndBox      (LOW:HIGH,1:MDIM)

  real,    allocatable :: cellEnergyDepot (:,:,:)
  integer, allocatable :: cellRayCount    (:,:,:,:)
  real,    pointer     :: solnData        (:,:,:,:)
!
!
!     ...Loop over all blocks containing active rays. Get all the data associated
!        with the current block.
!
!
  rayLast  = 0

  do blockNr = 1,thsc_rayBlockIDCount

     blockID = thsc_rayBlockID (blockNr)

     if (blockID < 1) then
         call Driver_abortFlash ("thsc_traceRays3DRec: block ID < 1 encountered! ")
     end if

     call Grid_getDeltas         (blockID, delta)
     call Grid_getBlkBC          (blockID, faces)
     call Grid_getBlkBoundBox    (blockID, bndBox)
     call Grid_getBlkPtr         (blockID, solnData, CENTER)
     call Grid_getBlkIndexLimits (blockID, blkLimits, blkLimitsGC, CENTER)

     deltaX    = delta (IAXIS)
     deltaY    = delta (JAXIS)
     deltaZ    = delta (KAXIS)
     deltaInvX = 1.0 / deltaX
     deltaInvY = 1.0 / deltaY
     deltaInvZ = 1.0 / deltaZ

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

     iminDerv  = iminBlock - 1
     imaxDerv  = imaxBlock + 1
     jminDerv  = jminBlock - 1
     jmaxDerv  = jmaxBlock + 1
     kminDerv  = kminBlock - 1
     kmaxDerv  = kmaxBlock + 1

     iminData  = iminBlock - 2    !
     imaxData  = imaxBlock + 2    !
     jminData  = jminBlock - 2    ! the gradient order is 2 for
     jmaxData  = jmaxBlock + 2    ! cell averaging algorithm
     kminData  = kminBlock - 2    !
     kmaxData  = kmaxBlock + 2    !

     iminGuard = blkLimitsGC (LOW ,IAXIS)
     imaxGuard = blkLimitsGC (HIGH,IAXIS)
     jminGuard = blkLimitsGC (LOW ,JAXIS)
     jmaxGuard = blkLimitsGC (HIGH,JAXIS)
     kminGuard = blkLimitsGC (LOW ,KAXIS)
     kmaxGuard = blkLimitsGC (HIGH,KAXIS)

     notEnoughGuardCells =     (iminDerv < iminGuard) &
                          .or. (imaxDerv > imaxGuard) &
                          .or. (jminDerv < jminGuard) &
                          .or. (jmaxDerv > jmaxGuard) &
                          .or. (kminDerv < kminGuard) &
                          .or. (kmaxDerv > kmaxGuard) &
                          .or. (iminData < iminGuard) &
                          .or. (imaxData > imaxGuard) &
                          .or. (jminData < jminGuard) &
                          .or. (jmaxData > jmaxGuard) &
                          .or. (kminData < kminGuard) &
                          .or. (kmaxData > kmaxGuard)

     if (notEnoughGuardCells) then
         call Driver_abortFlash ("thsc_traceRays3DRec: Not enough guard cells in 3D")
     end if

     iDimGuard   = imaxGuard - iminGuard + 1
     jDimGuard   = jmaxGuard - jminGuard + 1
     kDimGuard   = kmaxGuard - kminGuard + 1

     maxDimGuard = max (iDimGuard, jDimGuard, kDimGuard)

     allocate (thsc_cellCenters     (maxDimGuard  ,3))
     allocate (thsc_cellEdges       (maxDimGuard+1,3))
     allocate (thsc_cellDensity     (      iminBlock:imaxBlock , jminBlock:jmaxBlock , kminBlock:kmaxBlock))
     allocate (thsc_cellZbar        (      iminBlock:imaxBlock , jminBlock:jmaxBlock , kminBlock:kmaxBlock))
     allocate (thsc_cellNele        (      iminData :imaxData  , jminData :jmaxData  , kminData :kmaxData ))
     allocate (thsc_cellTele        (      iminData :imaxData  , jminData :jmaxData  , kminData :kmaxData ))
     allocate (thsc_cellGradNele    (1:3 , iminDerv :imaxDerv  , jminDerv :jmaxDerv  , kminDerv :kmaxDerv ))
     allocate (thsc_cellGradTele    (1:3 , iminDerv :imaxDerv  , jminDerv :jmaxDerv  , kminDerv :kmaxDerv ))

     includeGuardCells = .true.

     call Grid_getCellCoords (IAXIS, blockID, FACES,  includeGuardCells, thsc_cellEdges   (:,1), iDimGuard+1)
     call Grid_getCellCoords (JAXIS, blockID, FACES,  includeGuardCells, thsc_cellEdges   (:,2), jDimGuard+1)
     call Grid_getCellCoords (KAXIS, blockID, FACES,  includeGuardCells, thsc_cellEdges   (:,3), kDimGuard+1)
     call Grid_getCellCoords (IAXIS, blockID, CENTER, includeGuardCells, thsc_cellCenters (:,1), iDimGuard  )
     call Grid_getCellCoords (JAXIS, blockID, CENTER, includeGuardCells, thsc_cellCenters (:,2), jDimGuard  )
     call Grid_getCellCoords (KAXIS, blockID, CENTER, includeGuardCells, thsc_cellCenters (:,3), kDimGuard  )

     call thsc_blockData3DRec (iminBlock, imaxBlock,            &
                               jminBlock, jmaxBlock,            &
                               kminBlock, kmaxBlock,            &
                               iminData,  imaxData,             &
                               jminData,  jmaxData,             &
                               kminData,  kmaxData,             &
                               iminDerv,  imaxDerv,             &
                               jminDerv,  jmaxDerv,             &
                               kminDerv,  kmaxDerv,             &
                               deltaX,    deltaY,    deltaZ,    &
                               deltaInvX, deltaInvY, deltaInvZ, &
                               solnData (:,:,:,:)               )

     blockReflectMinX = (faces (LOW ,IAXIS) == REFLECTING)
     blockReflectMaxX = (faces (HIGH,IAXIS) == REFLECTING)
     blockReflectMinY = (faces (LOW ,JAXIS) == REFLECTING)
     blockReflectMaxY = (faces (HIGH,JAXIS) == REFLECTING)
     blockReflectMinZ = (faces (LOW ,KAXIS) == REFLECTING)
     blockReflectMaxZ = (faces (HIGH,KAXIS) == REFLECTING)
!
!
!     ...Process all rays associated with the current block (threaded version).
!
!
     numberOfRaysInBlock = thsc_rayNumberBlockID (blockNr)

     rayFirst = rayLast + 1
     rayLast  = rayLast + numberOfRaysInBlock

     !$omp parallel if (thsc_threadRayTrace)         &
     !$omp default (none)                            &
     !$omp private (cellRayCount,                    &
     !$omp          cellEnergyDepot)                 &
     !$omp shared  (timeStep,                        &
     !$omp          countRays,                       &
     !$omp          deflectRays,                     &
     !$omp          powerLossRays,                   &
     !$omp          depositEnergy,                   &
     !$omp          recordSpectrumRays,              &
     !$omp          rayFirst,  rayLast,              &
     !$omp          iminBlock, imaxBlock,            &
     !$omp          jminBlock, jmaxBlock,            &
     !$omp          kminBlock, kmaxBlock,            &
     !$omp          xminBlock, xmaxBlock,            &
     !$omp          yminBlock, ymaxBlock,            &
     !$omp          zminBlock, zmaxBlock,            &
     !$omp          deltaX, deltaY, deltaZ,          &
     !$omp          deltaInvX, deltaInvY, deltaInvZ, &
     !$omp          blockReflectMinX,                &
     !$omp          blockReflectMaxX,                &
     !$omp          blockReflectMinY,                &
     !$omp          blockReflectMaxY,                &
     !$omp          blockReflectMinZ,                &
     !$omp          blockReflectMaxZ,                &
     !$omp          solnData)
              
          allocate (cellRayCount    (iminBlock:imaxBlock,jminBlock:jmaxBlock,kminBlock:kmaxBlock,1:2))
          allocate (cellEnergyDepot (iminBlock:imaxBlock,jminBlock:jmaxBlock,kminBlock:kmaxBlock    ))

          if (countRays) then
              cellRayCount  (iminBlock:imaxBlock, jminBlock:jmaxBlock, kminBlock:kmaxBlock,1:2) = 0
          else
              cellRayCount  (iminBlock:imaxBlock, jminBlock:jmaxBlock, kminBlock:kmaxBlock,1  ) = &
              int (solnData (ICNT_VAR, iminBlock:imaxBlock, jminBlock:jmaxBlock, kminBlock:kmaxBlock))
          end if

          cellEnergyDepot (iminBlock:imaxBlock,jminBlock:jmaxBlock,kminBlock:kmaxBlock) = 0.0

          call thsc_traceBlockRays3DRec (timeStep,                          &
                                         countRays,                         &
                                         deflectRays,                       &
                                         powerLossRays,                     &
                                         depositEnergy,                     &
                                         recordSpectrumRays,                &
                                         rayFirst,  rayLast,                &
                                         iminBlock, imaxBlock,              &
                                         jminBlock, jmaxBlock,              &
                                         kminBlock, kmaxBlock,              &
                                         xminBlock, xmaxBlock,              &
                                         yminBlock, ymaxBlock,              &
                                         zminBlock, zmaxBlock,              &
                                         deltaX, deltaY, deltaZ,            &
                                         deltaInvX, deltaInvY, deltaInvZ,   &
                                         blockReflectMinX,                  &
                                         blockReflectMaxX,                  &
                                         blockReflectMinY,                  &
                                         blockReflectMaxY,                  &
                                         blockReflectMinZ,                  &
                                         blockReflectMaxZ,                  &
                                         solnData,                          &
                                                           cellRayCount,    &
                                                           cellEnergyDepot  )
!
!
!     ...The next section is a critical floating point accumulation from the various threads
!        and so the answer will depend on the number of threads and the thread schedule.
!
!
          if (countRays) then
              !$omp critical (RayCountTransfer)
                    solnData    (ICNT_VAR, iminBlock:imaxBlock, jminBlock:jmaxBlock, kminBlock:kmaxBlock) = &
                    solnData    (ICNT_VAR, iminBlock:imaxBlock, jminBlock:jmaxBlock, kminBlock:kmaxBlock) + &
                    real (cellRayCount (   iminBlock:imaxBlock, jminBlock:jmaxBlock, kminBlock:kmaxBlock, 1))
                    solnData    (SCNT_VAR, iminBlock:imaxBlock, jminBlock:jmaxBlock, kminBlock:kmaxBlock) = &
                    solnData    (SCNT_VAR, iminBlock:imaxBlock, jminBlock:jmaxBlock, kminBlock:kmaxBlock) + &
                    real (cellRayCount (   iminBlock:imaxBlock, jminBlock:jmaxBlock, kminBlock:kmaxBlock, 2))
              !$omp end critical (RayCountTransfer)
          end if

          if (depositEnergy) then
              !$omp critical (EnergyDepotTransfer)
                    solnData    (DEPO_VAR,iminBlock:imaxBlock, jminBlock:jmaxBlock, kminBlock:kmaxBlock) = &
                    solnData    (DEPO_VAR,iminBlock:imaxBlock, jminBlock:jmaxBlock, kminBlock:kmaxBlock) + &
                    cellEnergyDepot      (iminBlock:imaxBlock, jminBlock:jmaxBlock, kminBlock:kmaxBlock)
              !$omp end critical (EnergyDepotTransfer)
          end if

          deallocate (cellRayCount)
          deallocate (cellEnergyDepot)

     !$omp end parallel
!
!
!     ...Consider next block.
!
!
     deallocate (thsc_cellCenters    )
     deallocate (thsc_cellEdges      )
     deallocate (thsc_cellDensity    )
     deallocate (thsc_cellZbar       )
     deallocate (thsc_cellNele       )
     deallocate (thsc_cellTele       )
     deallocate (thsc_cellGradNele   )
     deallocate (thsc_cellGradTele   )

     call Grid_releaseBlkPtr (blockID, solnData, CENTER)

  end do
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_traceRays3DRec
