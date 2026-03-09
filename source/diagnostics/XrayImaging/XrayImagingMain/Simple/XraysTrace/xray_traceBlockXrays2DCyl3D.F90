!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XraysTrace/xray_traceBlockXrays2DCyl3D
!!
!! NAME
!!
!!  xray_traceBlockXrays2DCyl3D
!!
!! SYNOPSIS
!!
!!  call xray_traceBlockXrays2DCyl3D (integer (in) :: xrayFirst
!!                                    integer (in) :: xrayLast,
!!                                    integer (in) :: iminBlock,
!!                                    integer (in) :: imaxBlock,
!!                                    integer (in) :: jminBlock,
!!                                    integer (in) :: jmaxBlock,
!!                                    real    (in) :: rminBlock,
!!                                    real    (in) :: rmaxBlock,
!!                                    real    (in) :: zminBlock,
!!                                    real    (in) :: zmaxBlock,
!!                                    real    (in) :: deltaInvR,
!!                                    real    (in) :: deltaInvZ)
!!
!! DESCRIPTION
!!
!!  Traces the movement of the current collection of X-rays through one 2D cylindrical
!!  block for 3D X-ray tracing in 2D cylindrical domains. On exit, each X-ray has either:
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
!!  rminBlock : minimum radial coordinate limit of the block
!!  rmaxBlock : maximum radial coordinate limit of the block
!!  zminBlock : minimum  axial coordinate limit of the block
!!  zmaxBlock : maximum  axial coordinate limit of the block
!!  deltaInvR : inverse of the cell's radial dimension
!!  deltaInvZ : inverse of the cell's  axial dimension
!!
!! NOTES
!!        
!!  The code allows for threading to be used on the outer X-ray trace loop.
!!  The paths of the X-rays are straight lines through each 2D cylindrical
!!  (torus) cell.
!!
!!***

subroutine xray_traceBlockXrays2DCyl3D (xrayFirst, xrayLast,  &
                                        iminBlock, imaxBlock, &
                                        jminBlock, jmaxBlock, &
                                        rminBlock, rmaxBlock, &
                                        zminBlock, zmaxBlock, &
                                        deltaInvR, deltaInvZ  ) 

  use XrayImaging_data,  ONLY : xray_cellAttenuationCoeffs,  &
                                xray_cellBoundary,           &
                                xray_cellEdgesX,             &
                                xray_cellEdgesY,             &
                                xray_cellWallThickness,      &
                                xray_detectors,              &
                                xray_domainXmin,             &
                                xray_domainXmax,             &
                                xray_domainYmin,             &
                                xray_domainYmax,             &
                                xray_largestPositiveReal,    &
                                xray_maxAttenuation,         &
                                xray_XrayCount,              &
                                xray_Xrays,                  &
                                xray_XraysBatchDetector

  use Driver_interface,  ONLY : Driver_abortFlash

  use Xray_interface,    ONLY : xray_adjustRadialXY,     &
                                xray_recordXrayOnScreen

  implicit none

#include "constants.h"
#include "Flash.h"
#include "XrayImaging.h"

  integer, intent (in) :: xrayFirst, xrayLast
  integer, intent (in) :: iminBlock, imaxBlock
  integer, intent (in) :: jminBlock, jmaxBlock
  real,    intent (in) :: rminBlock, rmaxBlock
  real,    intent (in) :: zminBlock, zmaxBlock
  real,    intent (in) :: deltaInvR, deltaInvZ

  logical :: cellFaceMinR,  cellFaceMaxR
  logical :: cellFaceMinZ,  cellFaceMaxZ
  logical :: crossR, crossZ
  logical :: inBlock, onBlockBoundaryCell
  logical :: inDomain
  logical :: outOfBlock, outOfCell, inOldCell
  logical :: parallel2XYplane, parallel2Zaxis

  integer :: detector
  integer :: i,j
  integer :: xray, xrayBlk, xrayTag

  real    :: attenuation
  real    :: cellAttenuation
  real    :: cellWallThicknessHalf, cellWallThicknessTwo
  real    :: d,p,q
  real    :: distance
  real    :: dirR, dirX, dirY, dirZ
  real    :: dirX2Y2, dirX2Y2inv
  real    :: dirZinv
  real    :: dist2minR, dist2minZ
  real    :: dist2maxR, dist2maxZ
  real    :: pixelI, pixelJ
  real    :: posR, posX, posY, posZ, posRold
  real    :: rmaxCell, zmaxCell
  real    :: rminCell, zminCell
!
!
!     ...Define some variables.
!
!
  cellWallThicknessHalf = 0.5 * xray_cellWallThickness
  cellWallThicknessTwo  = 2.0 * xray_cellWallThickness

  detector = xray_XraysBatchDetector
!
!
!     ...Outer (threaded) loop over all 3D X-rays on the current processor. Only trace
!        X-rays that enter the block.
!
!
!$omp do schedule (dynamic)
  do xray = xrayFirst, xrayLast

     posX = xray_Xrays (XRAY_POSX, xray)
     posY = xray_Xrays (XRAY_POSY, xray)
     posZ = xray_Xrays (XRAY_POSZ, xray)
     posR = xray_Xrays (XRAY_POSR, xray)
     dirX = xray_Xrays (XRAY_DIRX, xray)
     dirY = xray_Xrays (XRAY_DIRY, xray)
     dirZ = xray_Xrays (XRAY_DIRZ, xray)

     xrayTag  = int (xray_Xrays (XRAY_TAGS, xray))
     xrayBlk  = int (xray_Xrays (XRAY_BLCK, xray))

     outOfBlock =     (posR < rminBlock) &
                 .or. (posR > rmaxBlock) &
                 .or. (posZ < zminBlock) &
                 .or. (posZ > zmaxBlock)

     if (outOfBlock) then
         write (*,*) ' xray    = ',xray
         call Driver_abortFlash ('[xray_traceBlockXrays2DCyl3D] ERROR: X-ray found out of block')
     end if
!
!
!     ...Find the indices (i,j) of the cell where the X-ray currently is inside
!        the block. Make sure that this cell actually belongs to one of the bordering
!        cells of the block.
!
!
     i = iminBlock + int ( (posR - rminBlock) * deltaInvR )
     j = jminBlock + int ( (posZ - zminBlock) * deltaInvZ )

     onBlockBoundaryCell = (     (i == iminBlock) &
                            .or. (i == imaxBlock) &
                            .or. (j == jminBlock) &
                            .or. (j == jmaxBlock) )

     if (.not.onBlockBoundaryCell) then
          call Driver_abortFlash ('[xray_traceBlockXrays2DCyl3D] ERROR: X-ray not in a block boundary cell')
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
     if (xray_cellBoundary (i,j,1) > 0.0) then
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
!        into the corresponding cell. Adjust the (x,y) X-ray position coordinates to
!        the new nudged radial component.
!
!
     rminCell = xray_cellEdgesX (i  )
     rmaxCell = xray_cellEdgesX (i+1)
     zminCell = xray_cellEdgesY (j  )
     zmaxCell = xray_cellEdgesY (j+1)

     dist2minR = abs (rminCell - posR)
     dist2maxR = abs (rmaxCell - posR)
     dist2minZ = abs (zminCell - posZ)
     dist2maxZ = abs (zmaxCell - posZ)

     cellFaceMinR = (dist2minR <= cellWallThicknessHalf)
     cellFaceMaxR = (dist2maxR <= cellWallThicknessHalf)
     cellFaceMinZ = (dist2minZ <= cellWallThicknessHalf)
     cellFaceMaxZ = (dist2maxZ <= cellWallThicknessHalf)

     posRold = posR

     if (cellFaceMinR) posR = rminCell + cellWallThicknessHalf
     if (cellFaceMaxR) posR = rmaxCell - cellWallThicknessHalf
     if (cellFaceMinZ) posZ = zminCell + cellWallThicknessHalf
     if (cellFaceMaxZ) posZ = zmaxCell - cellWallThicknessHalf

     if (posR /= posRold) then
         call xray_adjustRadialXY (posX, posY, dirX, dirY, posR, posRold)
     end if
!
!
!     ...Analyze the X-ray movement with respect to the domain. Pepare for X-ray tracing
!        through the block.
!
!
     dirX2Y2 = dirX * dirX + dirY * dirY

     parallel2Zaxis   = (dirX2Y2 == 0.0)
     parallel2XYplane = (dirZ    == 0.0)

     if (.not.parallel2Zaxis  ) dirX2Y2inv = 1.0 / dirX2Y2
     if (.not.parallel2XYplane) dirZinv    = 1.0 / dirZ
!
!
!     ...We are ready to follow the X-ray's straight line path through all the torus cells
!        of the current block. The current cell indices (i,j) and the previous cell indices
!        (ip,jp) will be updated as we move in a straight line through the block.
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
!        the straight 3D distance to the closest cell wall. The 3D line L describing the X-ray
!        can be written following parametric equation:
!
!                                       L = P + t * D
!
!        where P is the current position vector (posX, posY, posZ) and D is the X-ray direction
!        vector (dirX, dirY, dirZ). Since D is a unit vector, we can interpret it as a unit velocity
!        vector and t is the time parameter. Hence, since |D| = 1, t can also be viewed as the
!        distance traveled by the X-ray when reaching point L from point P. We have to determine
!        the 4 possible t's the X-ray needs to travel in order to reach the 4 delimiting surfaces
!        of the torus cell: rminCell, rmaxCell, zminCell and zmaxCell. For the axial z direction
!        this is the same as for the 3D cartesian domain. For the radial direction we have to
!        solve quadratic equations which may or may not have solutions in t.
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

        if (.not.parallel2Zaxis) then
             p = (posX * dirX + posY * dirY)         * dirX2Y2inv   ! this is 1/2 the value of the linear coeff
             q = (posR * posR - rminCell * rminCell) * dirX2Y2inv   ! must be > 0 due to nudging
             if (p < 0.0) then
                 d = p * p - q
                 if (d > 0.0) then
                     distance = min (distance, q / (- p + sqrt (d)))
                 end if
             end if
             q = (posR * posR - rmaxCell * rmaxCell) * dirX2Y2inv   ! must be < 0 due to nudging
             if (p > 0.0) then
                 distance = min (distance, q / (- p - sqrt (p * p - q)))
             else
                 distance = min (distance, - p + sqrt (p * p - q))
             end if
        end if

        if (distance == xray_largestPositiveReal) then
            call Driver_abortFlash ('[xray_traceBlockXrays2DCyl3D] ERROR: Infinite distance!')
        end if

        if (distance < 0.0) then
            call Driver_abortFlash ('[xray_traceBlockXrays2DCyl3D] ERROR: Negative distance X-ray!')
        end if

        posRold = posR                           ! the old R corresponding to the old X and Y position

        posX = posX + distance * dirX            ! the new X-ray x coordinate after traveling the 3D distance
        posY = posY + distance * dirY            ! the new X-ray y coordinate after traveling the 3D distance
        posZ = posZ + distance * dirZ            ! the new X-ray z coordinate after traveling the 3D distance
        posR = sqrt (posX * posX + posY * posY)  ! the new X-ray r coordinate after traveling the 3D distance

        if (posR > posRold) then
            dirR = 1.0                           ! the X-ray radial value is increasing
        else if (posR < posRold) then
            dirR = -1.0                          ! the X-ray radial value is decreasing
        else
            dirR = 0.0                           ! the X-ray radial value is stationary
        end if

        posRold = posR                           ! the old R corresponding to the new X and Y position

        cellAttenuation = xray_cellAttenuationCoeffs (i,j,1) * distance

        xray_Xrays (XRAY_ATTN, xray) = xray_Xrays (XRAY_ATTN, xray) + cellAttenuation
!
!
!     ...Check where the X-ray is currently located. It is an error, if the X-ray is found
!        outside of the current cell. On rare occasions, after solving the quadratic equation
!        for the new radial position, the X-ray is still considered to be found inside the old
!        cell. This happens when the discriminant of the quadratic equation is not exactly zero,
!        due to roundoff errors. In such a case square root of the discriminant leads to a
!        substantial distance error (always on the smaller distance side) and the X-ray stays
!        inside the old cell. The solution to this is to have the X-ray again make a distance
!        step inside the cell but now from the new position.
!
!
        outOfCell =     (posR < rminCell - cellWallThicknessTwo ) &    ! for debugging purposes, will be
                   .or. (posR > rmaxCell + cellWallThicknessTwo ) &    ! removed once the code is running
                   .or. (posZ < zminCell - cellWallThicknessHalf) &    ! properly (radial error tolerance
                   .or. (posZ > zmaxCell + cellWallThicknessHalf)      ! is larger than the axial one)

        if (outOfCell) then
            call Driver_abortFlash ('[xray_traceBlockXrays2DCyl3D] ERROR: We stepped out of a cell!')
        end if

        dist2minR = posR - rminCell
        dist2maxR = rmaxCell - posR
        dist2minZ = posZ - zminCell
        dist2maxZ = zmaxCell - posZ

        inOldCell =      (dist2minR >= cellWallThicknessHalf) &
                   .and. (dist2maxR >= cellWallThicknessHalf) &
                   .and. (dist2minZ >= cellWallThicknessHalf) &
                   .and. (dist2maxZ >= cellWallThicknessHalf)

        if (inOldCell) then
            cycle                         ! step again in the old cell from new position
        end if
!
!
!     ...At this stage, the X-ray must have entered a new cell. We have to determine: 1) which new
!        cell (i,j) it is and 2) the appropriate nudging values on the X-ray's radial and axial position.
!
!
        dist2minR = posR - rminCell                           ! negative, if rmin overshoot
        dist2maxR = rmaxCell - posR                           ! negative, if rmax overshoot
        dist2minZ = posZ - zminCell                           ! negative, if zmin overshoot
        dist2maxZ = zmaxCell - posZ                           ! negative, if zmax overshoot

        cellFaceMinR = (dist2minR <= cellWallThicknessHalf)   ! recognizes overshoot in rmin
        cellFaceMaxR = (dist2maxR <= cellWallThicknessHalf)   ! recognizes overshoot in rmax
        cellFaceMinZ = (dist2minZ <= cellWallThicknessHalf)   ! recognizes overshoot in zmin
        cellFaceMaxZ = (dist2maxZ <= cellWallThicknessHalf)   ! recognizes overshoot in zmax

        crossR = .false.
        crossZ = .false.

        if (cellFaceMinR) then
            if (dirR <= 0.0) then
                crossR = .true.              ! formally this is always true here, even if i does not change
                if (rminCell > 0.0) then
                    i = i - 1
                    posR = rminCell - cellWallThicknessHalf
                else
                    posX = - posX            ! reflection around the cylindrical axis
                    posY = - posY            ! reflection around the cylindrical axis
                    posR = + cellWallThicknessHalf
                end if
            else
                crossR = .false.
                posR = rminCell + cellWallThicknessHalf
            end if
        else if (cellFaceMaxR) then
            if (dirR >= 0.0) then
                 i = i + 1
                 crossR = .true.
                 posR = rmaxCell + cellWallThicknessHalf
             else
                 crossR = .false.
                 posR = rmaxCell - cellWallThicknessHalf
             end if
        end if

        if (cellFaceMinZ) then
            if (dirZ <= 0.0) then
                j = j - 1
                crossZ = .true.
                posZ = zminCell - cellWallThicknessHalf
            else
                crossZ = .false.
                posZ = zminCell + cellWallThicknessHalf
            end if
        else if (cellFaceMaxZ) then
            if (dirZ >= 0.0) then
                j = j + 1
                crossZ = .true.
                posZ = zmaxCell + cellWallThicknessHalf
            else
                crossZ = .false.
                posZ = zmaxCell - cellWallThicknessHalf
            end if
        end if

        inOldCell = (.not.crossR) .and. (.not.crossZ)

        if (inOldCell) then
            call Driver_abortFlash ('[xray_traceBlockXrays2DCyl3D] ERROR: We stayed in an old cell 2!')
        end if
!
!
!     ...We are now sure about the target torus cell. Check, if the target cell (i,j) is still within
!        the block. If it is, we continue tracing the X-ray through the remaining cells, unless the
!        target cell is a boundary cell, in which case we record it on the screen and take the next X-ray.
!        If the target cell is not within the block, store the X-ray's final position and take the next
!        X-ray. If the X-ray leaves the domain, record it on the screen.
!
!
        inBlock =      (i >= iminBlock) &
                 .and. (i <= imaxBlock) &
                 .and. (j >= jminBlock) &
                 .and. (j <= jmaxBlock)

        if (inBlock) then

            if (xray_cellBoundary (i,j,1) > 0.0) then
                pixelI      = xray_Xrays (XRAY_PXLI, xray)
                pixelJ      = xray_Xrays (XRAY_PXLJ, xray)
                attenuation = xray_Xrays (XRAY_ATTN, xray) + xray_maxAttenuation
                !$omp critical
                      call xray_recordXrayOnScreen (pixelI, pixelJ, attenuation, detector)
                !$omp end critical
                xray_Xrays (XRAY_BLCK, xray) = real (NONEXISTENT)
                exit
            end if

            rminCell = xray_cellEdgesX (i  )
            rmaxCell = xray_cellEdgesX (i+1)
            zminCell = xray_cellEdgesY (j  )
            zmaxCell = xray_cellEdgesY (j+1)

            if (posR /= posRold) then
                call xray_adjustRadialXY (posX, posY, dirX, dirY, posR, posRold)
            end if

        else

            inDomain =      (posR > xray_domainXmin) &
                      .and. (posR < xray_domainXmax) &
                      .and. (posZ > xray_domainYmin) &
                      .and. (posZ < xray_domainYmax)

            if (inDomain) then

                xray_Xrays (XRAY_POSX, xray) = posX
                xray_Xrays (XRAY_POSY, xray) = posY
                xray_Xrays (XRAY_POSZ, xray) = posZ
                xray_Xrays (XRAY_POSR, xray) = posR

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
end subroutine xray_traceBlockXrays2DCyl3D


!     K = 0
!     if (xrayTag == K) then
!         write (*,*) ' ------------------------ '
!         write (*,*) ' xray    = ',xray
!         write (*,*) ' tag     = ',xrayTag
!         write (*,*) ' block   = ',xrayBlk
!         write (*,*) ' rminBlk = ',rminBlock
!         write (*,*) ' rmaxBlk = ',rmaxBlock
!         write (*,*) ' zminBlk = ',zminBlock
!         write (*,*) ' zmaxBlk = ',zmaxBlock
!         write (*,*) ' posX    = ',posX
!         write (*,*) ' posY    = ',posY
!         write (*,*) ' posZ    = ',posZ
!         write (*,*) ' posR    = ',posR
!         write (*,*) ' dirX    = ',dirX
!         write (*,*) ' dirY    = ',dirY
!         write (*,*) ' dirZ    = ',dirZ
!         write (*,*) ' ------------- inside loop ------------------- '
!         write (*,*) ' rminCell = ',rminCell
!         write (*,*) ' rmaxCell = ',rmaxCell
!         write (*,*) ' zminCell = ',zminCell
!         write (*,*) ' zmaxCell = ',zmaxCell
!         write (*,*) ' dirX     = ',dirX
!         write (*,*) ' dirY     = ',dirY
!         write (*,*) ' distance = ',distance
!         write (*,*) ' new posX = ',posX
!         write (*,*) ' new posY = ',posY
!         write (*,*) ' new posZ = ',posZ
!         write (*,*) ' new posR = ',posR
!         write (*,*) ' new dirR = ',dirR
!         write (*,*) ' new attn = ',xray_Xrays (XRAY_ATTN, xray)
!         write (*,*) ' dist2minR = ',dist2minR
!         write (*,*) ' dist2maxR = ',dist2maxR
!         write (*,*) ' dist2minZ = ',dist2minZ
!         write (*,*) ' dist2maxZ = ',dist2maxZ
!         write (*,*) ' inOldCell = ',inOldCell
!         write (*,*) ' ndg posZ = ',posZ
!         write (*,*) ' ndg posR = ',posR
!         write (*,*) ' ndg posX = ',posX
!         write (*,*) ' ndg posY = ',posY
!     end if


!        outOfCell =     (posR < rminCell - cellWallThicknessTwo ) &    ! for debugging purposes
!                   .or. (posR > rmaxCell + cellWallThicknessTwo ) &    ! will be removed once the
!                   .or. (posZ < zminCell - cellWallThicknessHalf) &    ! code is running properly
!                   .or. (posZ > zmaxCell + cellWallThicknessHalf)
!
!        if (outOfCell) then
!            write (*,*) ' cellWallThicknessTwo = ',cellWallThicknessTwo
!            write (*,*) ' rminCell = ',rminCell
!            write (*,*) ' rmaxCell = ',rmaxCell
!            write (*,*) ' zminCell = ',zminCell
!            write (*,*) ' zmaxCell = ',zmaxCell
!            write (*,*) ' dirX     = ',dirX
!            write (*,*) ' dirY     = ',dirY
!            write (*,*) ' distance = ',distance
!            write (*,*) ' old posX = ',posX - distance * dirX
!            write (*,*) ' old posY = ',posY - distance * dirY
!            write (*,*) ' old posR = ',posRold
!            p = ((posX - distance * dirX) * dirX) * dirX2Y2inv
!            q = (posRold * posRold - rmaxCell * rmaxCell) * dirX2Y2inv
!            d = p * p - q
!            write (*,*) ' p        = ',p
!            write (*,*) ' q        = ',q
!            write (*,*) ' d        = ',d
!            write (*,*) ' new posX = ',posX
!            write (*,*) ' new posY = ',posY
!            write (*,*) ' new posZ = ',posZ
!            write (*,*) ' new posR = ',posR
!            write (*,*) ' new dirR = ',dirR
!            call Driver_abortFlash ('[xray_traceBlockXrays2DCyl3D] ERROR: We stepped out of a cell!')
!        end if


!            write (*,*) ' cellWallThicknessHalf = ',cellWallThicknessHalf
!            write (*,*) ' rminCell = ',rminCell
!            write (*,*) ' rmaxCell = ',rmaxCell
!            write (*,*) ' zminCell = ',zminCell
!            write (*,*) ' zmaxCell = ',zmaxCell
!            write (*,*) ' dirR         = ',dirR
!            write (*,*) ' dirZ         = ',dirZ
!            write (*,*) ' dist2minR    = ',dist2minR
!            write (*,*) ' dist2maxR    = ',dist2maxR
!            write (*,*) ' dist2minZ    = ',dist2minZ
!            write (*,*) ' dist2maxZ    = ',dist2maxZ
!            write (*,*) ' cellFaceMinR = ',cellFaceMinR
!            write (*,*) ' cellFaceMaxR = ',cellFaceMaxR
!            write (*,*) ' cellFaceMinZ = ',cellFaceMinZ
!            write (*,*) ' cellFaceMaxZ = ',cellFaceMaxZ
