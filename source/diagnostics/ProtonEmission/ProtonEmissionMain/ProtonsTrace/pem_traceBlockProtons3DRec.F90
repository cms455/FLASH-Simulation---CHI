!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonsTrace/pem_traceBlockProtons3DRec
!!
!! NAME
!!
!!  pem_traceBlockProtons3DRec
!!
!! SYNOPSIS
!!
!!  call pem_traceBlockProtons3DRec (integer (in)    :: protonFirst
!!                                   integer (in)    :: protonLast,
!!                                   integer (in)    :: iminBlock,
!!                                   integer (in)    :: imaxBlock,
!!                                   integer (in)    :: jminBlock,
!!                                   integer (in)    :: jmaxBlock,
!!                                   integer (in)    :: kminBlock,
!!                                   integer (in)    :: kmaxBlock,
!!                                   real    (in)    :: xminBlock,
!!                                   real    (in)    :: xmaxBlock,
!!                                   real    (in)    :: yminBlock,
!!                                   real    (in)    :: ymaxBlock,
!!                                   real    (in)    :: zminBlock,
!!                                   real    (in)    :: zmaxBlock,
!!                                   real    (in)    :: deltaX,
!!                                   real    (in)    :: deltaY,
!!                                   real    (in)    :: deltaZ,
!!                                   real    (in)    :: deltaInvX,
!!                                   real    (in)    :: deltaInvY,
!!                                   real    (in)    :: deltaInvZ,
!!                                   logical (in)    :: blockReflectMinX,
!!                                   logical (in)    :: blockReflectMaxX,
!!                                   logical (in)    :: blockReflectMinY,
!!                                   logical (in)    :: blockReflectMaxY,
!!                                   logical (in)    :: blockReflectMinZ,
!!                                   logical (in)    :: blockReflectMaxZ)
!!
!! DESCRIPTION
!!
!!  Traces the movement of the current collection of active protons through one block
!!  for those geometries consisting formally of 3D rectangular grids (cartesian).
!!  On exit, each proton has either:
!!
!!            i)  reached a different (yet unknown) block
!!           ii)  has reached the domain boundary and exited.
!!
!! ARGUMENTS
!!
!!  protonFirst      : first proton index to be considered
!!  protonLast       : last proton index to be considered
!!  iminBlock        : minimum cell i-index limit defining the interior block
!!  imaxBlock        : maximum cell i-index limit defining the interior block
!!  jminBlock        : minimum cell j-index limit defining the interior block
!!  jmaxBlock        : maximum cell j-index limit defining the interior block
!!  kminBlock        : minimum cell k-index limit defining the interior block
!!  kmaxBlock        : maximum cell k-index limit defining the interior block
!!  xminBlock        : minimum x-coordinate limit of the block
!!  xmaxBlock        : maximum x-coordinate limit of the block
!!  yminBlock        : minimum y-coordinate limit of the block
!!  ymaxBlock        : maximum y-coordinate limit of the block
!!  zminBlock        : minimum z-coordinate limit of the block
!!  zmaxBlock        : maximum z-coordinate limit of the block
!!  deltaX           : the cell's x-dimension
!!  deltaY           : the cell's y-dimension
!!  deltaZ           : the cell's z-dimension
!!  deltaInvX        : inverse of the cell's x-dimension
!!  deltaInvY        : inverse of the cell's y-dimension
!!  deltaInvZ        : inverse of the cell's z-dimension
!!  blockReflectMinX : is the block boundary on the minimum x-side reflective ?
!!  blockReflectMaxX : is the block boundary on the maximum x-side reflective ?
!!  blockReflectMinY : is the block boundary on the minimum y-side reflective ?
!!  blockReflectMaxY : is the block boundary on the maximum y-side reflective ?
!!  blockReflectMinZ : is the block boundary on the minimum z-side reflective ?
!!  blockReflectMaxZ : is the block boundary on the maximum z-side reflective ?
!!
!! NOTES
!!        
!!  The code allows for threading to be used on the outer proton trace loop.
!!  The paths of the protons are computed using the average Lorentz force for each cell. 
!!
!!***

subroutine pem_traceBlockProtons3DRec (protonFirst,  protonLast,          &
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
                                       blockReflectMaxZ                   ) 

  use ProtonEmission_data,      ONLY : pem_cellBfield,                  &
                                       pem_cellBoundary,                &
                                       pem_cellEdgesX,                  &
                                       pem_cellEdgesY,                  &
                                       pem_cellEdgesZ,                  &
                                       pem_cellEfield,                  &
                                       pem_cellStepTolerance,           &
                                       pem_cellWallThickness,           &
                                       pem_domainXmax,                  &
                                       pem_domainXmin,                  &
                                       pem_domainYmax,                  &
                                       pem_domainYmin,                  &
                                       pem_domainZmax,                  &
                                       pem_domainZmin,                  &
                                       pem_infiniteSpeed,               &
                                       pem_infiniteTime,                &
                                       pem_largestPositiveReal,         &
                                       pem_opaqueBoundaries,            &
                                       pem_protonChargePerMass,         &
                                       pem_protons,                     &
                                       pem_protonsOnBlockBoundary,      &
                                       pem_RungeKuttaMethod,            &
                                       pem_speedOfLightInv,             &
                                       pem_unitRoundoff,                &
                                       pem_useParabolicApproximation

  use RungeKutta_interface,     ONLY : RungeKutta_stepConfined

  use Driver_interface,         ONLY : Driver_abortFlash

  use pem_traceODEfunctionData, ONLY : BxInvC, ByInvC, BzInvC,       &
                                       Ex, Ey, Ez,                   &
                                       Qm,                           &
                                       xmaxCell, ymaxCell, zmaxCell, &
                                       xminCell, yminCell, zminCell

  use pem_interface,            ONLY : pem_maxConfinement3DRec,       &
                                       pem_minConfinement3DRec,       &
                                       pem_recordProtonOnScreen,      &
                                       pem_traceODEfunction3DRec,     &
                                       pem_time2FacesParabolicPath1D

  implicit none

#include "constants.h"
#include "Flash.h"
#include "ProtonEmission.h"

  integer, intent (in) :: protonFirst, protonLast   
  integer, intent (in) :: iminBlock, imaxBlock
  integer, intent (in) :: jminBlock, jmaxBlock
  integer, intent (in) :: kminBlock, kmaxBlock
  real,    intent (in) :: xminBlock, xmaxBlock
  real,    intent (in) :: yminBlock, ymaxBlock
  real,    intent (in) :: zminBlock, zmaxBlock
  real,    intent (in) :: deltaX, deltaY, deltaZ
  real,    intent (in) :: deltaInvX, deltaInvY, deltaInvZ
  logical, intent (in) :: blockReflectMinX
  logical, intent (in) :: blockReflectMaxX
  logical, intent (in) :: blockReflectMinY
  logical, intent (in) :: blockReflectMaxY
  logical, intent (in) :: blockReflectMinZ
  logical, intent (in) :: blockReflectMaxZ

  logical :: blockFaceMinX, blockFaceMaxX
  logical :: blockFaceMinY, blockFaceMaxY
  logical :: blockFaceMinZ, blockFaceMaxZ
  logical :: cellFaceMinX,  cellFaceMaxX
  logical :: cellFaceMinY,  cellFaceMaxY
  logical :: cellFaceMinZ,  cellFaceMaxZ
  logical :: crossX, crossY, crossZ
  logical :: inDomain, inBlock
  logical :: newCell
  logical :: onBlockBoundaryCell
  logical :: outOfCell
  logical :: parabolicPath
  logical :: protonOutOfBlock
  logical :: reflectX, reflectY, reflectZ
  logical :: velXgt0, velXlt0
  logical :: velYgt0, velYlt0
  logical :: velZgt0, velZlt0

  integer :: i,j,k
  integer :: ip,jp,kp
  integer :: proton
  integer :: protonTag
  integer :: protonBlk

  real    :: accX, accY, accZ
  real    :: cellWallThicknessHalf
  real    :: cellStepError, cellStepErrorX, cellStepErrorY, cellStepErrorZ
  real    :: crossTime, crossTimeHalf
  real    :: dist2minX, dist2minY, dist2minZ
  real    :: dist2maxX, dist2maxY, dist2maxZ
  real    :: jrkX, jrkY, jrkZ
  real    :: jerkError
  real    :: minDistance
  real    :: nudgeX, nudgeY, nudgeZ
  real    :: protonErrorFrac
  real    :: posX, posY, posZ
  real    :: stepTimeTry, stepTimeUsed, stepTimeNext
  real    :: timeX, timeY, timeZ
  real    :: velX, velY, velZ

  real    :: protonError     (1:6)   !
  real    :: protonErrorBase (1:6)   ! full-sized arrays including
  real    :: protonIn        (1:6)   ! possible diagnostic variables
  real    :: protonOut       (1:6)   !

  real, parameter :: sixth = 1.0/6.0
!
!
!     ...Define some variables.
!
!
  Qm = pem_protonChargePerMass

  cellStepErrorX = deltaX * pem_cellStepTolerance
  cellStepErrorY = deltaY * pem_cellStepTolerance
  cellStepErrorZ = deltaZ * pem_cellStepTolerance
  cellStepError  = min (cellStepErrorX, cellStepErrorY, cellStepErrorZ)
  cellWallThicknessHalf = 0.5 * pem_cellWallThickness

  protonErrorFrac = 1.0                           ! this means the error is controlled by the base only

  protonErrorBase (1)  = cellStepErrorX           ! error bar on posX
  protonErrorBase (2)  = cellStepErrorY           ! error bar on posY
  protonErrorBase (3)  = cellStepErrorZ           ! error bar on posZ
  protonErrorBase (4)  = pem_infiniteSpeed        ! this in effect puts no error bars on velX yet
  protonErrorBase (5)  = pem_infiniteSpeed        ! this in effect puts no error bars on velY yet
  protonErrorBase (6)  = pem_infiniteSpeed        ! this in effect puts no error bars on velZ yet
!
!
!     ...Outer (threaded) loop over all protons associated with the current block.
!
!
!$omp do schedule (dynamic)
  do proton = protonFirst , protonLast

     posX = pem_protons (EMPROTON_POSX,proton)
     posY = pem_protons (EMPROTON_POSY,proton)
     posZ = pem_protons (EMPROTON_POSZ,proton)
     velX = pem_protons (EMPROTON_VELX,proton)
     velY = pem_protons (EMPROTON_VELY,proton)
     velZ = pem_protons (EMPROTON_VELZ,proton)

     protonTag  = int (pem_protons (EMPROTON_TAGS,proton))  ! for debug purposes only
     protonBlk  = int (pem_protons (EMPROTON_BLCK,proton))  ! for debug purposes only

     protonOutOfBlock =     (posX < xminBlock) &
                       .or. (posX > xmaxBlock) &
                       .or. (posY < yminBlock) &
                       .or. (posY > ymaxBlock) &
                       .or. (posZ < zminBlock) &
                       .or. (posZ > zmaxBlock)

     if (protonOutOfBlock) then
         call Driver_abortFlash ('[pem_traceBlockProtons3DRec] ERROR: proton found out of block')
     end if
!
!
!     ...Find the cell indices (i,j,k) of the current block in which the proton is.
!        There are two possible scenarios:
!
!          1) The proton has just been emitted and is thus located at a cell center
!             inside the block.
!
!          2) The proton has already been traced through the first block (where it
!             was emitted) and is sitting on the current block boundary.
!
!        We perform checks according to these two scenarios, which is controlled
!        by a special keyword set at emission proton creation time.
!
!
     i = iminBlock + int ( (posX - xminBlock) * deltaInvX )
     j = jminBlock + int ( (posY - yminBlock) * deltaInvY )
     k = kminBlock + int ( (posZ - zminBlock) * deltaInvZ )

     if (pem_protonsOnBlockBoundary) then

         dist2minX = posX - xminBlock
         dist2maxX = xmaxBlock - posX
         dist2minY = posY - yminBlock
         dist2maxY = ymaxBlock - posY
         dist2minZ = posZ - zminBlock
         dist2maxZ = zmaxBlock - posZ

         minDistance = min (dist2minX, dist2maxX, &
                            dist2minY, dist2maxY, &
                            dist2minZ, dist2maxZ)

         if (minDistance > pem_cellWallThickness) then
             call Driver_abortFlash ('[pem_traceBlockProtons3DRec] ERROR: proton too far inside the block')
         end if

         onBlockBoundaryCell = (     (i == iminBlock) &
                                .or. (i == imaxBlock) &
                                .or. (j == jminBlock) &
                                .or. (j == jmaxBlock) &
                                .or. (k == kminBlock) &
                                .or. (k == kmaxBlock) )

         if (.not.onBlockBoundaryCell) then
              call Driver_abortFlash ('[pem_traceBlockProtons3DRec] ERROR: proton not in a block boundary cell')
         end if

     else

         protonOutOfBlock = (     (i < iminBlock) &
                             .or. (i > imaxBlock) &
                             .or. (j < jminBlock) &
                             .or. (j > jmaxBlock) &
                             .or. (k < kminBlock) &
                             .or. (k > kmaxBlock) )

         if (protonOutOfBlock) then
             call Driver_abortFlash ('[pem_traceBlockProtons3DRec] ERROR: proton found out of block cells')
         end if

     end if
!
!
!     ...If the opaque boundary condition is on, check if the current cell belongs to
!        a boundary and stop the proton if necessary.
!
!
     if (pem_opaqueBoundaries .and. pem_cellBoundary (i,j,k) > 0.0) then
         pem_protons (EMPROTON_BLCK,proton) = real (NONEXISTENT)
         cycle
     end if
!
!
!     ...The proton is in a proper cell. In case the proton is considered to be sitting
!        on a cell face, make sure the proton is also properly nudged into the corresponding
!        cell.
!
!
     xminCell = pem_cellEdgesX (i  )
     xmaxCell = pem_cellEdgesX (i+1)
     yminCell = pem_cellEdgesY (j  )
     ymaxCell = pem_cellEdgesY (j+1)
     zminCell = pem_cellEdgesZ (k  )
     zmaxCell = pem_cellEdgesZ (k+1)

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
!     ...Get the electric and magnetic field components in the (i,j,k) cell.
!
!
     Ex = pem_cellEfield (1,i,j,k)              !
     Ey = pem_cellEfield (2,i,j,k)              ! units: Gauss
     Ez = pem_cellEfield (3,i,j,k)              !

     BxInvC = pem_cellBfield (1,i,j,k)          !
     ByInvC = pem_cellBfield (2,i,j,k)          ! units: Gauss / c
     BzInvC = pem_cellBfield (3,i,j,k)          !
!
!
!     ...We are ready to follow the proton's path through all the cells of the current
!        block. The current cell indices (i,j,k) and the previous cell indices (ip,jp,kp)
!        will be updated as we move through the block.
!
!
!-------------------- Loop following proton through cells in block --------------------------------------------
!
!
     stepTimeNext = pem_infiniteTime

     do                                ! indefinite loop through the block cells
                                       ! will be broken (exit) by the various conditions
                                       ! of the proton (out of block, out of domain, etc)
!
!
!     ...From the current position, velocity and accelleration of the proton, we determine
!        the parabolic crossing time to the closest cell wall. Then there are 2 possible
!        ways the proton can be traced through the cell:
!
!             1) The parabolic approximation has been found to be valid (low E/B, high speed).
!                In this case we use the parabolic crossing time directly to calculate the
!                new position and velocity of the proton on the cell wall.
!
!             2) The parabolic approximation is not valid, in which case we have to use the
!                confined RK integrator. The parabolic crossing time can be used as a first
!                approximation guess for the RK stepper. Assemble the vector of dependent
!                variables to be passed to the RK stepper. Since this will be a confined RK
!                step, we also pass the minimum/maximum cell wall coordinates. The RK stepper
!                has to stay within the cell boundaries until one of the cell walls is hit.
!                After the confined RK step has been taken, check if the errors are within the
!                error bars.
!
!
        accX = Qm * (Ex + BzInvC * velY - ByInvC * velZ)    ! parabolic acceleration in x-direction
        accY = Qm * (Ey + BxInvC * velZ - BzInvC * velX)    ! parabolic acceleration in y-direction
        accZ = Qm * (Ez + ByInvC * velX - BxInvC * velY)    ! parabolic acceleration in z-direction

        timeX = pem_time2FacesParabolicPath1D (posX, velX, accX, xminCell, xmaxCell, pem_infiniteTime)
        timeY = pem_time2FacesParabolicPath1D (posY, velY, accY, yminCell, ymaxCell, pem_infiniteTime)
        timeZ = pem_time2FacesParabolicPath1D (posZ, velZ, accZ, zminCell, zmaxCell, pem_infiniteTime)

        crossTime = min (timeX, timeY, timeZ)

        if (crossTime == pem_infiniteTime .or. crossTime == 0.0) then
            call Driver_abortFlash ('[pem_traceBlockProtons3DRec] ERROR: infinite/zero cell crossing time')
        end if

        if (pem_useParabolicApproximation) then
            jrkX = Qm * (BzInvC * accY - ByInvC * accZ)     ! jerk in x-direction
            jrkY = Qm * (BxInvC * accZ - BzInvC * accX)     ! jerk in y-direction
            jrkZ = Qm * (ByInvC * accX - BxInvC * accY)     ! jerk in z-direction
            jerkError = sixth * max (abs (jrkX), abs (jrkY), abs (jrkZ)) * crossTime * crossTime * crossTime
            parabolicPath = jerkError <= cellStepError
        else
            parabolicPath = .false.
        end if

        if (parabolicPath) then

            crossTimeHalf = 0.5 * crossTime

            posX = posX + (velX + accX * crossTimeHalf) * crossTime
            posY = posY + (velY + accY * crossTimeHalf) * crossTime
            posZ = posZ + (velZ + accZ * crossTimeHalf) * crossTime

            velX = velX + (accX + jrkX * crossTimeHalf) * crossTime
            velY = velY + (accY + jrkY * crossTimeHalf) * crossTime
            velZ = velZ + (accZ + jrkZ * crossTimeHalf) * crossTime

        else

            stepTimeTry = min (crossTime, stepTimeNext)

            if (stepTimeTry == pem_infiniteTime .or. stepTimeTry == 0.0) then
                call Driver_abortFlash ('[pem_traceBlockProtons3DRec] ERROR: infinite/zero cell stepping time')
            end if

            protonIn (1)  = posX
            protonIn (2)  = posY
            protonIn (3)  = posZ
            protonIn (4)  = velX
            protonIn (5)  = velY
            protonIn (6)  = velZ

            call  RungeKutta_stepConfined (pem_RungeKuttaMethod,        &
                                           pem_traceODEfunction3DRec,   &
                                           3,                           &  ! # of confined variables
                                           0.0,                         &  ! dummy time -> ODE time independent 
                                           protonIn        (1:6),       &
                                           pem_minConfinement3DRec,     &  ! lower limit confinement function
                                           pem_maxConfinement3DRec,     &  ! upper limit confinement function
                                           protonErrorFrac,             &
                                           protonErrorBase (1:6),       &
                                           stepTimeTry,                 &
                                           stepTimeUsed,                &  ! actual stepping time used
                                           stepTimeNext,                &  ! estimates of next stepping time
                                           protonOut       (1:6),       &
                                           protonError     (1:6)        )  ! can be +ve or -ve

            if (any (abs (protonError (1:6)) > protonErrorFrac * protonErrorBase (1:6))) then
                call Driver_abortFlash ('[pem_traceBlockProtons3DRec] ERROR: error(s) in RK step out of bounds!')
            end if

            posX = protonOut (1)
            posY = protonOut (2)
            posZ = protonOut (3)
            velX = protonOut (4)
            velY = protonOut (5)
            velZ = protonOut (6)

        end if
!
!
!     ...Check where the proton is currently located.
!
!
        outOfCell =     (posX < xminCell - cellWallThicknessHalf) &    ! for debugging purposes
                   .or. (posX > xmaxCell + cellWallThicknessHalf) &    ! will be removed once the
                   .or. (posY < yminCell - cellWallThicknessHalf) &    ! code is running properly
                   .or. (posY > ymaxCell + cellWallThicknessHalf) &
                   .or. (posZ < zminCell - cellWallThicknessHalf) &
                   .or. (posZ > zmaxCell + cellWallThicknessHalf)

        if (outOfCell) then
            call Driver_abortFlash ('[pem_traceBlockProtons3DRec] ERROR: We stepped out of a cell!')
        end if

        newCell =     (posX < xminCell + cellWallThicknessHalf) &      ! checks, if the proton
                 .or. (posX > xmaxCell - cellWallThicknessHalf) &      ! is considered to be on
                 .or. (posY < yminCell + cellWallThicknessHalf) &      ! one of the cell walls
                 .or. (posY > ymaxCell - cellWallThicknessHalf) &
                 .or. (posZ < zminCell + cellWallThicknessHalf) &
                 .or. (posZ > zmaxCell - cellWallThicknessHalf)
!
!
!     ...If, at the current stage, the proton enters a new cell, we have to determine: 1) which new
!        cell (i,j,k) it is and 2) the appropriate nudging values on the proton's position. Due to
!        possible reflective boundary conditions on the block faces, it can happen that the proton
!        stays in the original cell. After handling the logistics inside the following 'if'
!        statement, the new cell indices i,j,k are either the old ones or new ones.
!
!
        if (newCell) then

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
                call Driver_abortFlash ('[pem_traceBlockProtons3DRec] ERROR: proton to far away from cell face')
            end if

            cellFaceMinX = (dist2minX <= cellWallThicknessHalf)
            cellFaceMaxX = (dist2maxX <= cellWallThicknessHalf)
            cellFaceMinY = (dist2minY <= cellWallThicknessHalf)
            cellFaceMaxY = (dist2maxY <= cellWallThicknessHalf)
            cellFaceMinZ = (dist2minZ <= cellWallThicknessHalf)
            cellFaceMaxZ = (dist2maxZ <= cellWallThicknessHalf)

            velXgt0 = (velX > 0.0)
            velXlt0 = (velX < 0.0)
            velYgt0 = (velY > 0.0)
            velYlt0 = (velY < 0.0)
            velZgt0 = (velZ > 0.0)
            velZlt0 = (velZ < 0.0)

            crossX = .false.
            crossY = .false.
            crossZ = .false.

            nudgeX = 0.0
            nudgeY = 0.0
            nudgeZ = 0.0

            ip = i
            jp = j
            kp = k

            if (cellFaceMinX) then

                posX   = xminCell
                nudgeX = + cellWallThicknessHalf

                if (velXlt0) then
                    i = i - 1
                    crossX = .true.
                end if

            else if (cellFaceMaxX) then

                posX   = xmaxCell
                nudgeX = - cellWallThicknessHalf

                if (velXgt0) then
                    i = i + 1
                    crossX = .true.
                end if

            end if

            if (cellFaceMinY) then

                posY   = yminCell
                nudgeY = + cellWallThicknessHalf

                if (velYlt0) then
                    j = j - 1
                    crossY = .true.
                end if

            else if (cellFaceMaxY) then

                posY   = ymaxCell
                nudgeY = - cellWallThicknessHalf

                if (velYgt0) then
                    j = j + 1
                    crossY = .true.
                end if

            end if

            if (cellFaceMinZ) then

                posZ   = zminCell
                nudgeZ = + cellWallThicknessHalf

                if (velZlt0) then
                    k = k - 1
                    crossZ = .true.
                end if

            else if (cellFaceMaxZ) then

                posZ   = zmaxCell
                nudgeZ = - cellWallThicknessHalf

                if (velZgt0) then
                    k = k + 1
                    crossZ = .true.
                end if

            end if

            blockFaceMinX = (posX == xminBlock)
            blockFaceMaxX = (posX == xmaxBlock)
            blockFaceMinY = (posY == yminBlock)
            blockFaceMaxY = (posY == ymaxBlock)
            blockFaceMinZ = (posZ == zminBlock)
            blockFaceMaxZ = (posZ == zmaxBlock)

            reflectX =     (blockFaceMinX .and. blockReflectMinX .and. velXlt0) &
                      .or. (blockFaceMaxX .and. blockReflectMaxX .and. velXgt0)
            reflectY =     (blockFaceMinY .and. blockReflectMinY .and. velYlt0) &
                      .or. (blockFaceMaxY .and. blockReflectMaxY .and. velYgt0)
            reflectZ =     (blockFaceMinZ .and. blockReflectMinZ .and. velZlt0) &
                      .or. (blockFaceMaxZ .and. blockReflectMaxZ .and. velZgt0)

            if (reflectX) then
                i = ip
                velX = - velX
                crossX = .false.
            end if

            if (reflectY) then
                j = jp
                velY = - velY
                crossY = .false.
            end if

            if (reflectZ) then
                k = kp
                velZ = - velZ
                crossZ = .false.
            end if

            if (crossX) then
                nudgeX = (i - ip) * cellWallThicknessHalf
            end if

            if (crossY) then
                nudgeY = (j - jp) * cellWallThicknessHalf
            end if

            if (crossZ) then
                nudgeZ = (k - kp) * cellWallThicknessHalf
            end if

            posX = posX + nudgeX
            posY = posY + nudgeY
            posZ = posZ + nudgeZ

            newCell = crossX .or. crossY .or. crossZ

        end if
!
!
!     ...We are now sure about the target cell. Check, if the target cell (i,j,k) is still within
!        the block. If the target cell is not within the block, check if the proton coordinates are
!        still within the defined domain. If not, store its latest data and mark it as nonexistent.
!        If the proton is still within the domain boundaries, exit the current block loop.
!
!
        inBlock =      (i >= iminBlock) &
                 .and. (i <= imaxBlock) &
                 .and. (j >= jminBlock) &
                 .and. (j <= jmaxBlock) &
                 .and. (k >= kminBlock) &
                 .and. (k <= kmaxBlock)

        if (inBlock) then

            if (newCell) then

                if (pem_opaqueBoundaries .and. pem_cellBoundary (i,j,k) > 0.0) then
                    pem_protons (EMPROTON_BLCK,proton) = real (NONEXISTENT)
                    exit
                end if

                Ex = pem_cellEfield (1,i,j,k)
                Ey = pem_cellEfield (2,i,j,k)
                Ez = pem_cellEfield (3,i,j,k)

                BxInvC = pem_cellBfield (1,i,j,k)
                ByInvC = pem_cellBfield (2,i,j,k)
                BzInvC = pem_cellBfield (3,i,j,k)

                xminCell = pem_cellEdgesX (i  )
                xmaxCell = pem_cellEdgesX (i+1)
                yminCell = pem_cellEdgesY (j  )
                ymaxCell = pem_cellEdgesY (j+1)
                zminCell = pem_cellEdgesZ (k  )
                zmaxCell = pem_cellEdgesZ (k+1)

                stepTimeNext = pem_infiniteTime

            end if

        else

            inDomain =      (posX > pem_domainXmin) &
                      .and. (posX < pem_domainXmax) &
                      .and. (posY > pem_domainYmin) &
                      .and. (posY < pem_domainYmax) &
                      .and. (posZ > pem_domainZmin) &
                      .and. (posZ < pem_domainZmax)

            if (inDomain) then

                pem_protons (EMPROTON_POSX,proton) = posX
                pem_protons (EMPROTON_POSY,proton) = posY
                pem_protons (EMPROTON_POSZ,proton) = posZ
                pem_protons (EMPROTON_VELX,proton) = velX
                pem_protons (EMPROTON_VELY,proton) = velY
                pem_protons (EMPROTON_VELZ,proton) = velZ

            else

                pem_protons (EMPROTON_BLCK,proton) = real (NONEXISTENT)  ! remove proton from domain

                posX = posX - nudgeX                                     ! undo the nudging
                posY = posY - nudgeY                                     ! since it is not
                posZ = posZ - nudgeZ                                     ! needed anymore

                !$omp critical
                      call pem_recordProtonOnScreen (posX, posY, posZ, velX, velY, velZ)
                !$omp end critical

            end if
     
            exit

        end if
!
!
!-------------------- End loop following proton through cells in block --------------------------------------------
!
!
     end do
!
!
!     ...Consider next proton.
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
end subroutine pem_traceBlockProtons3DRec

!     if (protonTag == 1) then
!         write (*,*) ' i,j,k = ',i,j,k
!         write (*,*) ' posX = ',posX
!         write (*,*) ' posY = ',posY
!         write (*,*) ' posZ = ',posZ
!         write (*,*) ' velX = ',velX
!         write (*,*) ' velY = ',velY
!         write (*,*) ' velZ = ',velZ
!         write (*,*) ' xminCell = ',xminCell
!         write (*,*) ' yminCell = ',yminCell
!         write (*,*) ' zminCell = ',zminCell
!         write (*,*) ' xmaxCell = ',xmaxCell
!         write (*,*) ' ymaxCell = ',ymaxCell
!         write (*,*) ' zmaxCell = ',zmaxCell
!         write (*,*) ' stepTimeTry = ',stepTimeTry
!     end if
