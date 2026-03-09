!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XraysTrace/xray_traceBlockXrays3DRec
!!
!! NAME
!!
!!  xray_traceBlockXrays3DRec
!!
!! SYNOPSIS
!!
!!  call xray_traceBlockXrays3DRec (integer (in) :: xrayFirst
!!                                  integer (in) :: xrayLast,
!!                                  integer (in) :: iminBlock,
!!                                  integer (in) :: imaxBlock,
!!                                  integer (in) :: jminBlock,
!!                                  integer (in) :: jmaxBlock,
!!                                  integer (in) :: kminBlock,
!!                                  integer (in) :: kmaxBlock,
!!                                  real    (in) :: xminBlock,
!!                                  real    (in) :: xmaxBlock,
!!                                  real    (in) :: yminBlock,
!!                                  real    (in) :: ymaxBlock,
!!                                  real    (in) :: zminBlock,
!!                                  real    (in) :: zmaxBlock,
!!                                  real    (in) :: deltaInvX,
!!                                  real    (in) :: deltaInvY,
!!                                  real    (in) :: deltaInvZ)
!!
!! DESCRIPTION
!!
!!  Traces the movement of the current collection of X-rays through one block
!!  for those geometries consisting formally of 3D rectangular grids (cartesian).
!!  On exit, each X-ray has either:
!!
!!            i)  reached a different (yet unknown) block
!!           ii)  has reached the domain boundary and exited
!!
!! ARGUMENTS
!!
!!  xrayFirst : first X-ray index to be considered
!!  xrayLast  : last X-ray index to be considered
!!  iminBlock : minimum cell i-index limit defining the interior block
!!  imaxBlock : maximum cell i-index limit defining the interior block
!!  jminBlock : minimum cell j-index limit defining the interior block
!!  jmaxBlock : maximum cell j-index limit defining the interior block
!!  kminBlock : minimum cell k-index limit defining the interior block
!!  kmaxBlock : maximum cell k-index limit defining the interior block
!!  xminBlock : minimum x-coordinate limit of the block
!!  xmaxBlock : maximum x-coordinate limit of the block
!!  yminBlock : minimum y-coordinate limit of the block
!!  ymaxBlock : maximum y-coordinate limit of the block
!!  zminBlock : minimum z-coordinate limit of the block
!!  zmaxBlock : maximum z-coordinate limit of the block
!!  deltaInvX : inverse of the cell's x-dimension
!!  deltaInvY : inverse of the cell's y-dimension
!!  deltaInvZ : inverse of the cell's z-dimension
!!
!! NOTES
!!        
!!  The code allows for threading to be used on the outer X-ray trace loop.
!!  The paths of the X-rays are straight lines through each cell. 
!!
!!***

subroutine xray_traceBlockXrays3DRec (xrayFirst, xrayLast,           &
                                      iminBlock, imaxBlock,          &
                                      jminBlock, jmaxBlock,          &
                                      kminBlock, kmaxBlock,          &
                                      xminBlock, xmaxBlock,          &
                                      yminBlock, ymaxBlock,          &
                                      zminBlock, zmaxBlock,          &
                                      deltaInvX, deltaInvY, deltaInvZ) 

  use XrayImaging_data,  ONLY : xray_cellAttenuationCoeffs,  &
                                xray_cellBoundary,           &
                                xray_cellEdgesX,             &
                                xray_cellEdgesY,             &
                                xray_cellEdgesZ,             &
                                xray_cellWallThickness,      &
                                xray_detectors,              &
                                xray_domainXmin,             &
                                xray_domainXmax,             &
                                xray_domainYmin,             &
                                xray_domainYmax,             &
                                xray_domainZmin,             &
                                xray_domainZmax,             &
                                xray_largestPositiveReal,    &
                                xray_maxAttenuation,         &
                                xray_XrayCount,              &
                                xray_Xrays,                  &
                                xray_XraysBatchDetector

  use Driver_interface,  ONLY : Driver_abortFlash

  use Xray_interface,    ONLY : xray_recordXrayOnScreen

  implicit none

#include "constants.h"
#include "Flash.h"
#include "XrayImaging.h"

  integer, intent (in) :: xrayFirst, xrayLast
  integer, intent (in) :: iminBlock, imaxBlock
  integer, intent (in) :: jminBlock, jmaxBlock
  integer, intent (in) :: kminBlock, kmaxBlock
  real,    intent (in) :: xminBlock, xmaxBlock
  real,    intent (in) :: yminBlock, ymaxBlock
  real,    intent (in) :: zminBlock, zmaxBlock
  real,    intent (in) :: deltaInvX, deltaInvY, deltaInvZ

  logical :: cellFaceMinX,  cellFaceMaxX
  logical :: cellFaceMinY,  cellFaceMaxY
  logical :: cellFaceMinZ,  cellFaceMaxZ
  logical :: crossX, crossY, crossZ
  logical :: inBlock, onBlockBoundaryCell
  logical :: inDomain
  logical :: outOfBlock, outOfCell, inOldCell
  logical :: parallel2XYplane, parallel2XZplane, parallel2YZplane

  integer :: detector
  integer :: i,j,k
  integer :: xray, xrayBlk, xrayTag

  real    :: attenuation
  real    :: cellAttenuation
  real    :: cellWallThicknessHalf
  real    :: distance
  real    :: dirX, dirY, dirZ
  real    :: dirXinv, dirYinv, dirZinv
  real    :: dist2minX, dist2minY, dist2minZ
  real    :: dist2maxX, dist2maxY, dist2maxZ
  real    :: minDistance
  real    :: pixelI, pixelJ
  real    :: posX, posY, posZ
  real    :: xmaxCell, ymaxCell, zmaxCell
  real    :: xminCell, yminCell, zminCell
!
!
!     ...Define some variables.
!
!
  cellWallThicknessHalf = 0.5 * xray_cellWallThickness

  detector = xray_XraysBatchDetector
!
!
!     ...Outer (threaded) loop over all X-rays associated with the current block.
!
!
!$omp do schedule (dynamic)
  do xray = xrayFirst, xrayLast

     posX = xray_Xrays (XRAY_POSX, xray)
     posY = xray_Xrays (XRAY_POSY, xray)
     posZ = xray_Xrays (XRAY_POSZ, xray)
     dirX = xray_Xrays (XRAY_DIRX, xray)
     dirY = xray_Xrays (XRAY_DIRY, xray)
     dirZ = xray_Xrays (XRAY_DIRZ, xray)

     xrayTag  = int (xray_Xrays (XRAY_TAGS, xray))
     xrayBlk  = int (xray_Xrays (XRAY_BLCK, xray))

     outOfBlock =     (posX < xminBlock) &
                 .or. (posX > xmaxBlock) &
                 .or. (posY < yminBlock) &
                 .or. (posY > ymaxBlock) &
                 .or. (posZ < zminBlock) &
                 .or. (posZ > zmaxBlock)

     if (outOfBlock) then
         call Driver_abortFlash ('[xray_traceBlockXrays3DRec] ERROR: X-ray found out of block')
     end if
!
!
!     ...Find the indices (i,j,k) of the cell where the X-ray currently is inside
!        the block. Make sure that this cell actually belongs to one of the bordering
!        cells of the block.
!
!
     i = iminBlock + int ( (posX - xminBlock) * deltaInvX )
     j = jminBlock + int ( (posY - yminBlock) * deltaInvY )
     k = kminBlock + int ( (posZ - zminBlock) * deltaInvZ )

     onBlockBoundaryCell = (     (i == iminBlock) &
                            .or. (i == imaxBlock) &
                            .or. (j == jminBlock) &
                            .or. (j == jmaxBlock) &
                            .or. (k == kminBlock) &
                            .or. (k == kmaxBlock) )

     if (.not.onBlockBoundaryCell) then
         call Driver_abortFlash ('[xray_traceBlockXrays3DRec] ERROR: X-ray not in a block boundary cell')
     end if
!
!
!     ...Check if the current cell belongs to a boundary. In this case we add a large positive
!        value to the exponential attenuation coefficient and record the X-ray on the screen.
!        The added attenuation will be so large, that the recorded screen X-ray will have a zero
!        X-ray intensity. Of course, we don't have to trace this X-ray through the other cells
!        in the block.
!
!
     if (xray_cellBoundary (i,j,k) > 0.0) then
         pixelI      = xray_Xrays (XRAY_PXLI, xray)
         pixelJ      = xray_Xrays (XRAY_PXLJ, xray)
         attenuation = xray_Xrays (XRAY_ATTN, xray) + xray_maxAttenuation
         !$omp critical
               call xray_recordXrayOnScreen (pixelI, pixelJ, attenuation, detector)
         !$omp end critical
         xray_Xrays (XRAY_BLCK, xray) = real (NONEXISTENT)
         cycle  ! take next X-ray
     end if
!
!
!     ...The X-ray enters the cell for sure. Make sure the X-ray is also properly nudged
!        into the cell.
!
!
     xminCell = xray_cellEdgesX (i  )
     xmaxCell = xray_cellEdgesX (i+1)
     yminCell = xray_cellEdgesY (j  )
     ymaxCell = xray_cellEdgesY (j+1)
     zminCell = xray_cellEdgesZ (k  )
     zmaxCell = xray_cellEdgesZ (k+1)

     dist2minX = abs (xminCell - posX)
     dist2maxX = abs (xmaxCell - posX)
     dist2minY = abs (yminCell - posY)
     dist2maxY = abs (ymaxCell - posY)
     dist2minZ = abs (zminCell - posZ)
     dist2maxZ = abs (zmaxCell - posZ)

     cellFaceMinX = (dist2minX <= cellWallThicknessHalf)
     cellFaceMaxX = (dist2maxX <= cellWallThicknessHalf)
     cellFaceMinY = (dist2minY <= cellWallThicknessHalf)
     cellFaceMaxY = (dist2maxY <= cellWallThicknessHalf)
     cellFaceMinZ = (dist2minZ <= cellWallThicknessHalf)
     cellFaceMaxZ = (dist2maxZ <= cellWallThicknessHalf)

     if (cellFaceMinX) posX = xminCell + cellWallThicknessHalf
     if (cellFaceMaxX) posX = xmaxCell - cellWallThicknessHalf
     if (cellFaceMinY) posY = yminCell + cellWallThicknessHalf
     if (cellFaceMaxY) posY = ymaxCell - cellWallThicknessHalf
     if (cellFaceMinZ) posZ = zminCell + cellWallThicknessHalf
     if (cellFaceMaxZ) posZ = zmaxCell - cellWallThicknessHalf
!
!
!     ...Analyze the X-ray movement with respect to the domain. Pepare for X-ray tracing
!        through the block.
!
!
     parallel2XYplane = (dirZ == 0.0)
     parallel2XZplane = (dirY == 0.0)
     parallel2YZplane = (dirX == 0.0)

     if (.not.parallel2XYplane) dirZinv = 1.0 / dirZ
     if (.not.parallel2XZplane) dirYinv = 1.0 / dirY
     if (.not.parallel2YZplane) dirXinv = 1.0 / dirX
!
!
!     ...We are ready to follow the X-ray's straight line path through all the cells of the
!        current block. The current cell indices (i,j,k) and the previous cell indices
!        (ip,jp,kp) will be updated as we move in a straight line through the block.
!
!
!-------------------- Loop following X-ray through cells in block --------------------------------------------
!
!
     do                              ! indefinite loop through the block cells
                                     ! will be broken (exit) by the various conditions
                                     ! of the X-ray (out of block, out of domain, etc)
!
!
!     ...From the current position and direction vector of the current X-ray, we determine
!        the straight 3D distance to the closest cell wall.
!
!
        distance = xray_largestPositiveReal

        if (.not.parallel2XYplane) then
            if (dirZ < 0.0) then
                distance = min (distance, (zminCell - posZ) * dirZinv)
            else
                distance = min (distance, (zmaxCell - posZ) * dirZinv)
            end if
        end if

        if (.not.parallel2XZplane) then
            if (dirY < 0.0) then
                distance = min (distance, (yminCell - posY) * dirYinv)
            else
                distance = min (distance, (ymaxCell - posY) * dirYinv)
            end if
        end if

        if (.not.parallel2YZplane) then
            if (dirX < 0.0) then
                distance = min (distance, (xminCell - posX) * dirXinv)
            else
                distance = min (distance, (xmaxCell - posX) * dirXinv)
            end if
        end if

        if (distance == xray_largestPositiveReal) then
            call Driver_abortFlash ('[xray_traceBlockXrays3DRec] ERROR: Infinite distance!')
        end if

        posX = posX + distance * dirX       ! the new X-ray x coordinate after traveling the 3D distance
        posY = posY + distance * dirY       ! the new X-ray y coordinate after traveling the 3D distance
        posZ = posZ + distance * dirZ       ! the new X-ray z coordinate after traveling the 3D distance

        cellAttenuation = xray_cellAttenuationCoeffs (i,j,k) * distance

        xray_Xrays (XRAY_ATTN, xray) = xray_Xrays (XRAY_ATTN, xray) + cellAttenuation
!
!
!     ...Check where the X-ray is currently located. It is an error, if the X-ray is not found
!        within a cell wall.
!
!
        outOfCell =     (posX < xminCell - cellWallThicknessHalf) &    ! for debugging purposes
                   .or. (posX > xmaxCell + cellWallThicknessHalf) &    ! will be removed once the
                   .or. (posY < yminCell - cellWallThicknessHalf) &    ! code is running properly
                   .or. (posY > ymaxCell + cellWallThicknessHalf) &
                   .or. (posZ < zminCell - cellWallThicknessHalf) &
                   .or. (posZ > zmaxCell + cellWallThicknessHalf)

        if (outOfCell) then
            call Driver_abortFlash ('[xray_traceBlockXrays3DRec] ERROR: We stepped out of a cell!')
        end if

        inOldCell =      (posX > xminCell + cellWallThicknessHalf) &    ! for debugging purposes
                   .and. (posX < xmaxCell - cellWallThicknessHalf) &    ! will be removed once the
                   .and. (posY > yminCell + cellWallThicknessHalf) &    ! code is running properly
                   .and. (posY < ymaxCell - cellWallThicknessHalf) &
                   .and. (posZ > zminCell + cellWallThicknessHalf) &
                   .and. (posZ < zmaxCell - cellWallThicknessHalf)

        if (inOldCell) then
            call Driver_abortFlash ('[xray_traceBlockXrays3DRec] ERROR: We stayed in an old cell 1!')
        end if
!
!
!     ...At this stage, the X-ray must have entered a new cell. We have to determine: 1) which new
!        cell (i,j,k) it is and 2) the appropriate nudging values on the X-ray's position.
!
!
        dist2minX = abs (xminCell - posX)
        dist2maxX = abs (xmaxCell - posX)
        dist2minY = abs (yminCell - posY)
        dist2maxY = abs (ymaxCell - posY)
        dist2minZ = abs (zminCell - posZ)
        dist2maxZ = abs (zmaxCell - posZ)

        minDistance = min (dist2minX, dist2maxX, &
                           dist2minY, dist2maxY, &
                           dist2minZ, dist2maxZ)

        if (minDistance > cellWallThicknessHalf) then
            call Driver_abortFlash ('[xray_traceBlockXrays3DRec] ERROR: X-ray to far away from cell face')
        end if

        cellFaceMinX = (dist2minX <= cellWallThicknessHalf)
        cellFaceMaxX = (dist2maxX <= cellWallThicknessHalf)
        cellFaceMinY = (dist2minY <= cellWallThicknessHalf)
        cellFaceMaxY = (dist2maxY <= cellWallThicknessHalf)
        cellFaceMinZ = (dist2minZ <= cellWallThicknessHalf)
        cellFaceMaxZ = (dist2maxZ <= cellWallThicknessHalf)

        crossX = .false.
        crossY = .false.
        crossZ = .false.

        if (cellFaceMinX) then
            if (dirX < 0.0) then
                i = i - 1
                crossX = .true.
                posX = xminCell - cellWallThicknessHalf
            else
                crossX = .false.
                posX = xminCell + cellWallThicknessHalf
            end if
        else if (cellFaceMaxX) then
             if (dirX > 0.0) then
                 i = i + 1
                 crossX = .true.
                 posX = xmaxCell + cellWallThicknessHalf
             else
                 crossX = .false.
                 posX = xmaxCell - cellWallThicknessHalf
             end if
        end if

        if (cellFaceMinY) then
            if (dirY < 0.0) then
                j = j - 1
                crossY = .true.
                posY = yminCell - cellWallThicknessHalf
            else
                crossY = .false.
                posY = yminCell + cellWallThicknessHalf
            end if
        else if (cellFaceMaxY) then
            if (dirY > 0.0) then
                j = j + 1
                crossY = .true.
                posY = ymaxCell + cellWallThicknessHalf
            else
                crossY = .false.
                posY = ymaxCell - cellWallThicknessHalf
            end if
        end if

        if (cellFaceMinZ) then
            if (dirZ < 0.0) then
                k = k - 1
                crossZ = .true.
                posZ = zminCell - cellWallThicknessHalf
            else
                crossZ = .false.
                posZ = zminCell + cellWallThicknessHalf
            end if
        else if (cellFaceMaxZ) then
            if (dirZ > 0.0) then
                k = k + 1
                crossZ = .true.
                posZ = zmaxCell + cellWallThicknessHalf
            else
                crossZ = .false.
                posZ = zmaxCell - cellWallThicknessHalf
            end if
        end if

        inOldCell = (.not.crossX) .and. (.not.crossY) .and. (.not.crossZ)

        if (inOldCell) then
            call Driver_abortFlash ('[xray_traceBlockXrays3DRec] ERROR: We stayed in an old cell 2!')
        end if
!
!
!     ...We are now sure about the target cell. Check, if the target cell (i,j,k) is still within the block.
!        If it is, we continue tracing the X-ray through the remaining cells, unless the target cell
!        is a boundary cell, in which case we record it on the screen and take the next X-ray. If the target
!        cell is not within the block, store the X-ray's final position and take the next X-ray. If the X-ray
!        leaves the domain, record it on the screen.
!
!
        inBlock =      (i >= iminBlock) &
                 .and. (i <= imaxBlock) &
                 .and. (j >= jminBlock) &
                 .and. (j <= jmaxBlock) &
                 .and. (k >= kminBlock) &
                 .and. (k <= kmaxBlock)

        if (inBlock) then

            if (xray_cellBoundary (i,j,k) > 0.0) then
                pixelI      = xray_Xrays (XRAY_PXLI, xray)
                pixelJ      = xray_Xrays (XRAY_PXLJ, xray)
                attenuation = xray_Xrays (XRAY_ATTN, xray) + xray_maxAttenuation
                !$omp critical
                      call xray_recordXrayOnScreen (pixelI, pixelJ, attenuation, detector)
                !$omp end critical
                xray_Xrays (XRAY_BLCK, xray) = real (NONEXISTENT)
                exit
            end if

            xminCell = xray_cellEdgesX (i  )
            xmaxCell = xray_cellEdgesX (i+1)
            yminCell = xray_cellEdgesY (j  )
            ymaxCell = xray_cellEdgesY (j+1)
            zminCell = xray_cellEdgesZ (k  )
            zmaxCell = xray_cellEdgesZ (k+1)

        else

            inDomain =      (posX > xray_domainXmin) &
                      .and. (posX < xray_domainXmax) &
                      .and. (posY > xray_domainYmin) &
                      .and. (posY < xray_domainYmax) &
                      .and. (posZ > xray_domainZmin) &
                      .and. (posZ < xray_domainZmax)

            if (inDomain) then

                xray_Xrays (XRAY_POSX, xray) = posX
                xray_Xrays (XRAY_POSY, xray) = posY
                xray_Xrays (XRAY_POSZ, xray) = posZ

            else

                pixelI      = xray_Xrays (XRAY_PXLI, xray)
                pixelJ      = xray_Xrays (XRAY_PXLJ, xray)
                attenuation = xray_Xrays (XRAY_ATTN, xray)
                !$omp critical
                      call xray_recordXrayOnScreen (pixelI, pixelJ, attenuation, detector)
                !$omp end critical
                xray_Xrays (XRAY_BLCK, xray) = real (NONEXISTENT)

            end if

            exit
        end if
!
!
!-------------------- End loop following X-ray through cells in block --------------------------------------------
!
!
     end do
!
!
!     ...Consider next X-ray.
!
!
  end do
!$omp end do nowait
!
!
!     ...Ready!
!
!
  return
end subroutine xray_traceBlockXrays3DRec


!     K = 0
!     if (xrayTag == K) then
!         write (*,*) ' ------------------------ '
!         write (*,*) ' xray    = ',xray
!         write (*,*) ' tag     = ',xrayTag
!         write (*,*) ' block   = ',xrayBlk
!         write (*,*) ' xminBlk = ',xminBlock
!         write (*,*) ' xmaxBlk = ',xmaxBlock
!         write (*,*) ' yminBlk = ',yminBlock
!         write (*,*) ' ymaxBlk = ',ymaxBlock
!         write (*,*) ' zminBlk = ',zminBlock
!         write (*,*) ' zmaxBlk = ',zmaxBlock
!         write (*,*) ' posX    = ',posX
!         write (*,*) ' posY    = ',posY
!         write (*,*) ' posZ    = ',posZ
!         write (*,*) ' dirX    = ',dirX
!         write (*,*) ' dirY    = ',dirY
!         write (*,*) ' dirZ    = ',dirZ
!         write (*,*) ' ------------- inside loop ------------------- '
!         write (*,*) ' xminCell = ',xminCell
!         write (*,*) ' xmaxCell = ',xmaxCell
!         write (*,*) ' yminCell = ',yminCell
!         write (*,*) ' ymaxCell = ',ymaxCell
!         write (*,*) ' zminCell = ',zminCell
!         write (*,*) ' zmaxCell = ',zmaxCell
!         write (*,*) ' distance = ',distance
!         write (*,*) ' new posX = ',posX
!         write (*,*) ' new posY = ',posY
!         write (*,*) ' new posZ = ',posZ
!         write (*,*) ' new attn = ',xray_Xrays (XRAY_ATTN, xray)
!         write (*,*) ' dist2minX = ',dist2minX
!         write (*,*) ' dist2maxX = ',dist2maxX
!         write (*,*) ' dist2minY = ',dist2minY
!         write (*,*) ' dist2maxY = ',dist2maxY
!         write (*,*) ' dist2minZ = ',dist2minZ
!         write (*,*) ' dist2maxZ = ',dist2maxZ
!         write (*,*) ' inOldCell = ',inOldCell
!         write (*,*) ' ndg posX = ',posX
!         write (*,*) ' ndg posY = ',posY
!         write (*,*) ' ndg posZ = ',posZ
!     end if
