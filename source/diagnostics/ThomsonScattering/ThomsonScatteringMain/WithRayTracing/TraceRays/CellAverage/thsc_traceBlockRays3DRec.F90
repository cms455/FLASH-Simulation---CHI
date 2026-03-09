!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/TraceRays/CellAverage/thsc_traceBlockRays3DRec
!!
!! NAME
!!
!!  thsc_traceBlockRays3DRec
!!
!! SYNOPSIS
!!
!!  call thsc_traceBlockRays3DRec (real    (in)    :: timeStep,
!!                                 logical (in)    :: countRays,
!!                                 logical (in)    :: deflectRays,
!!                                 logical (in)    :: powerLossRays,
!!                                 logical (in)    :: depositEnergy,
!!                                 logical (in)    :: recordSpectrumRays,
!!                                 integer (in)    :: rayFirst
!!                                 integer (in)    :: rayLast,
!!                                 integer (in)    :: iminBlock,
!!                                 integer (in)    :: imaxBlock,
!!                                 integer (in)    :: jminBlock,
!!                                 integer (in)    :: jmaxBlock,
!!                                 integer (in)    :: kminBlock,
!!                                 integer (in)    :: kmaxBlock,
!!                                 real    (in)    :: xminBlock,
!!                                 real    (in)    :: xmaxBlock,
!!                                 real    (in)    :: yminBlock,
!!                                 real    (in)    :: ymaxBlock,
!!                                 real    (in)    :: zminBlock,
!!                                 real    (in)    :: zmaxBlock,
!!                                 real    (in)    :: deltaX,
!!                                 real    (in)    :: deltaY,
!!                                 real    (in)    :: deltaZ,
!!                                 real    (in)    :: deltaInvX,
!!                                 real    (in)    :: deltaInvY,
!!                                 real    (in)    :: deltaInvZ,
!!                                 logical (in)    :: blockReflectMinX,
!!                                 logical (in)    :: blockReflectMaxX,
!!                                 logical (in)    :: blockReflectMinY,
!!                                 logical (in)    :: blockReflectMaxY,
!!                                 logical (in)    :: blockReflectMinZ,
!!                                 logical (in)    :: blockReflectMaxZ,
!!                                 real    (in)    :: blockData     (:,:,:,:)
!!                                 integer (inout) :: cellRayCount  (:,:,:,:),
!!                                 real    (inout) :: cellEnergyDepot (:,:,:))
!!
!! DESCRIPTION
!!
!!  Traces the movement of the current collection of active rays through one block
!!  for those geometries consisting formally of 3D rectangular grids (cartesian).
!!  On exit, each ray has either:
!!
!!            i)  reached a different (yet unknown) block
!!           ii)  has been absorbed -> is nonexistent
!!          iii)  has reached the domain boundary and exited -> is nonexistent.
!!
!! ARGUMENTS
!!
!!  timeStep           : current timestep value
!!  countRays          : if true, the laser (I) / detector (S) rays are counted
!!  deflectRays        : if true, the laser (I) / detector (S) rays are deflected
!!  powerLossRays      : if true, the laser (I) / detector (S) rays lose power when traversing domain
!!  depositEnergy      : if true, the laser rays deposit their energy in the domain
!!  recordSpectrumRays : if true, the laser and detector spectrum ray properties are recorded
!!  rayFirst           : first ray index to be considered
!!  rayLast            : last ray index to be considered
!!  iminBlock          : minimum cell i-index limit defining the interior block
!!  imaxBlock          : maximum cell i-index limit defining the interior block
!!  jminBlock          : minimum cell j-index limit defining the interior block
!!  jmaxBlock          : maximum cell j-index limit defining the interior block
!!  kminBlock          : minimum cell k-index limit defining the interior block
!!  kmaxBlock          : maximum cell k-index limit defining the interior block
!!  xminBlock          : minimum x-coordinate limit of the block
!!  xmaxBlock          : maximum x-coordinate limit of the block
!!  yminBlock          : minimum y-coordinate limit of the block
!!  ymaxBlock          : maximum y-coordinate limit of the block
!!  zminBlock          : minimum z-coordinate limit of the block
!!  zmaxBlock          : maximum z-coordinate limit of the block
!!  deltaX             : the cell's x-dimension
!!  deltaY             : the cell's y-dimension
!!  deltaZ             : the cell's z-dimension
!!  deltaInvX          : inverse of the cell's x-dimension
!!  deltaInvY          : inverse of the cell's y-dimension
!!  deltaInvZ          : inverse of the cell's z-dimension
!!  blockReflectMinX   : is the block boundary on the minimum x-side reflective ?
!!  blockReflectMaxX   : is the block boundary on the maximum x-side reflective ?
!!  blockReflectMinY   : is the block boundary on the minimum y-side reflective ?
!!  blockReflectMaxY   : is the block boundary on the maximum y-side reflective ?
!!  blockReflectMinZ   : is the block boundary on the minimum z-side reflective ?
!!  blockReflectMaxZ   : is the block boundary on the maximum z-side reflective ?
!!  blockData          : four-dimensional array containing the block data
!!  cellRayCount       : integer array collecting the laser (I) and detector (S) ray count for each cell
!!  cellEnergyDepot    : real array collecting the ray energy deposition for each cell
!!
!! NOTES
!!        
!!  The code allows for threading to be used on the outer ray trace loop.
!!  The paths of the rays are computed using the geometric optics approximation.
!!
!!  If the routine is called on the second pass with countRays = false, depositEnergy = true
!!  and recordSpectrumRays = true, the array 'cellRayCount' will only contain meaningful
!!  data in the (:,:,:,1) position and (i,j,k,1) > 0 indicates the number ID of an interaction
!!  region (IR) cell at i,j,k position in the block. If (i,j,k,1) = 0, then the i,j,k cell
!!  of the block does not belong to the interaction region.
!!
!!***

subroutine thsc_traceBlockRays3DRec (timeStep,                          &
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
                                     blockData,                         &
                                                       cellRayCount,    &
                                                       cellEnergyDepot  ) 

  use ThomsonScattering_data,  ONLY : thsc_Boltzmann,                   &
                                      thsc_cellCenters,                 &
                                      thsc_cellDensity,                 &
                                      thsc_cellEdges,                   &
                                      thsc_cellGradNele,                &
                                      thsc_cellGradTele,                &
                                      thsc_cellIRstored,                &
                                      thsc_cellNele,                    &
                                      thsc_cellTele,                    &
                                      thsc_cellTimeEnergyDeposition,    &
                                      thsc_cellZbar,                    &
                                      thsc_cellWallThickness,           &
                                      thsc_domainXmax,                  &
                                      thsc_domainXmin,                  &
                                      thsc_domainYmax,                  &
                                      thsc_domainYmin,                  &
                                      thsc_domainZmax,                  &
                                      thsc_domainZmin,                  &
                                      thsc_electronMass,                &
                                      thsc_electronCharge,              &
                                      thsc_energyOutTimestep,           &
                                      thsc_infiniteTime,                &
                                      thsc_rays,                        &
                                      thsc_rayZeroPower,                &
                                      thsc_speedOfLightSquared,         &
                                      thsc_unitRoundoff

  use Driver_interface,        ONLY : Driver_abortFlash

  use thsc_interface,          ONLY : thsc_CoulombFactor,             &
                                      thsc_inverseBremsstrahlungRate, &
                                      thsc_parabolicPathLength3D,     &
                                      thsc_recordSpectrumCell,        &
                                      thsc_recordSpectrumRay,         &
                                      thsc_time2FacesParabolicPath1D

  implicit none

#include "constants.h"
#include "Flash.h"
#include "ThomsonScattering.h"

  real,    intent (in)    :: timeStep
  logical, intent (in)    :: countRays
  logical, intent (in)    :: deflectRays
  logical, intent (in)    :: powerLossRays
  logical, intent (in)    :: depositEnergy
  logical, intent (in)    :: recordSpectrumRays
  integer, intent (in)    :: rayFirst,  rayLast   
  integer, intent (in)    :: iminBlock, imaxBlock
  integer, intent (in)    :: jminBlock, jmaxBlock
  integer, intent (in)    :: kminBlock, kmaxBlock
  real,    intent (in)    :: xminBlock, xmaxBlock
  real,    intent (in)    :: yminBlock, ymaxBlock
  real,    intent (in)    :: zminBlock, zmaxBlock
  real,    intent (in)    :: deltaX, deltaY, deltaZ
  real,    intent (in)    :: deltaInvX, deltaInvY, deltaInvZ
  logical, intent (in)    :: blockReflectMinX
  logical, intent (in)    :: blockReflectMaxX
  logical, intent (in)    :: blockReflectMinY
  logical, intent (in)    :: blockReflectMaxY
  logical, intent (in)    :: blockReflectMinZ
  logical, intent (in)    :: blockReflectMaxZ
  real,    intent (in)    :: blockData (:,:,:,:)
  integer, intent (inout) :: cellRayCount    (iminBlock:imaxBlock,jminBlock:jmaxBlock,kminBlock:kmaxBlock,1:2)
  real,    intent (inout) :: cellEnergyDepot (iminBlock:imaxBlock,jminBlock:jmaxBlock,kminBlock:kmaxBlock)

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
  logical :: rayCrossesBoundaryX, rayCrossesBoundaryY, rayCrossesBoundaryZ
  logical :: rayOutOfBlock
  logical :: recordSpectrumCell
  logical :: reflectX, reflectY, reflectZ
  logical :: stationaryRay
  logical :: velXeq0, velXgt0, velXlt0
  logical :: velYeq0, velYgt0, velYlt0
  logical :: velZeq0, velZgt0, velZlt0

  integer :: i,j,k
  integer :: ip,jp,kp
  integer :: ray, rayBeam, rayTag, rayType
  integer :: tagIR

  integer, parameter :: detectorRay = 2
  integer, parameter :: laserRay    = 1

  real    :: a,b,c,d
  real    :: accX, accY, accZ
  real    :: c2div1nc, c2div2nc, c2div4nc
  real    :: cellDensity
  real    :: cellEnergy
  real    :: cellMass
  real    :: cellPower
  real    :: cellVolume, cellVolumeInv
  real    :: cellWallThicknessHalf
  real    :: cellZbar
  real    :: centerCellX, centerCellY, centerCellZ
  real    :: centerNele, centerNeleOld, centerTele
  real    :: crossTime, crossTimeHalf
  real    :: dist2minX, dist2minY, dist2minZ
  real    :: dist2maxX, dist2maxY, dist2maxZ
  real    :: distX, distY, distZ
  real    :: distXOld, distYOld, distZOld
  real    :: gradNeleX, gradNeleY, gradNeleZ
  real    :: gradNeleXOld, gradNeleYOld, gradNeleZOld
  real    :: gradTeleX, gradTeleY, gradTeleZ
  real    :: integral
  real    :: length
  real    :: lnLambda
  real    :: minDistance
  real    :: Nele, NeleOld
  real    :: nu
  real    :: nudgeX, nudgeY, nudgeZ
  real    :: powerLossFactor
  real    :: R,S,U,W
  real    :: rayCritDens, rayCritDensInv
  real    :: rayPower
  real    :: rayX, rayY, rayZ
  real    :: Tele
  real    :: timeX, timeY, timeZ
  real    :: velX, velY, velZ
  real    :: vnewFactor, vnewSqr
  real    :: xminCell, yminCell, zminCell
  real    :: xmaxCell, ymaxCell, zmaxCell

  real, parameter :: GaussianRoot1 = 1.577350269189626         ! is 1 + 1/sqrt(3) for integration limits [0,1]
  real, parameter :: GaussianRoot2 = 4.226497308103742e-01     ! is 1 - 1/sqrt(3) for integration limits [0,1]
!
!
!     ...Check for some conflicting actions.
!
!
  if (countRays .and. (depositEnergy .or. recordSpectrumRays)) then
      call Driver_abortFlash ('[thsc_traceBlockRays3DRec] No depositEnergy/recordSpectrumRays if countRays = true!')
  end if
!
!
!     ...Define some variables. Fix the cell volume, which is independent of the cell location
!        inside the block.
!
!
  cellVolume            = deltaX * deltaY * deltaZ
  cellVolumeInv         = 1.0 / cellVolume
  cellWallThicknessHalf = 0.5 * thsc_cellWallThickness
!
!
!     ...Outer (threaded) loop over all rays associated with the current block.
!
!
!$omp do schedule (dynamic)
  do ray = rayFirst , rayLast

     rayBeam        = int (thsc_rays (TRAY_BEAM,ray))
     rayTag         = int (thsc_rays (TRAY_TAGS,ray))
     rayType        = int (thsc_rays (TRAY_TYPE,ray))
     rayX           =      thsc_rays (TRAY_POSX,ray)
     rayY           =      thsc_rays (TRAY_POSY,ray)
     rayZ           =      thsc_rays (TRAY_POSZ,ray)
     velX           =      thsc_rays (TRAY_VELX,ray)
     velY           =      thsc_rays (TRAY_VELY,ray)
     velZ           =      thsc_rays (TRAY_VELZ,ray)
     rayPower       =      thsc_rays (TRAY_POWR,ray)
     rayCritDens    =      thsc_rays (TRAY_DENC,ray)
     rayCritDensInv = 1.0 / rayCritDens

     c2div1nc = thsc_speedOfLightSquared * rayCritDensInv
     c2div4nc = 0.25 * c2div1nc
     c2div2nc = c2div4nc + c2div4nc

     if (rayType == TRAY_LASERTYPE) then
         rayType = laserRay                         ! this means rayType = 1
     else if (rayType == TRAY_DETECTORTYPE) then
         rayType = detectorRay                      ! this means rayType = 2
     else
         call Driver_abortFlash ('[thsc_traceBlockRays3DRec] ERROR: Unknown ray type!')
     end if
!
!
!     ...Find the indices (i,j,k) of the initial cell through which the ray will
!        enter the block. We know for sure that the ray enters the block, because
!        otherwise it would not be on the current block list. Check, on which of
!        the six possible faces the ray currently is.
!
!
     rayOutOfBlock =     (rayX < xminBlock) &
                    .or. (rayX > xmaxBlock) &
                    .or. (rayY < yminBlock) &
                    .or. (rayY > ymaxBlock) &
                    .or. (rayZ < zminBlock) &
                    .or. (rayZ > zmaxBlock)

     if (rayOutOfBlock) then
         call Driver_abortFlash ('[thsc_traceBlockRays3DRec] ERROR: ray found out of block')
     end if

     dist2minX = rayX - xminBlock
     dist2maxX = xmaxBlock - rayX
     dist2minY = rayY - yminBlock
     dist2maxY = ymaxBlock - rayY
     dist2minZ = rayZ - zminBlock
     dist2maxZ = zmaxBlock - rayZ

     minDistance = min (dist2minX, dist2maxX, &
                        dist2minY, dist2maxY, &
                        dist2minZ, dist2maxZ)

     if (minDistance > thsc_cellWallThickness) then
         call Driver_abortFlash ('[thsc_traceBlockRays3DRec] ERROR: ray too far inside the block')
     end if

     i = iminBlock + int ( (rayX - xminBlock) * deltaInvX )
     j = jminBlock + int ( (rayY - yminBlock) * deltaInvY )
     k = kminBlock + int ( (rayZ - zminBlock) * deltaInvZ )

     onBlockBoundaryCell = (     (i == iminBlock) &
                            .or. (i == imaxBlock) &
                            .or. (j == jminBlock) &
                            .or. (j == jmaxBlock) &
                            .or. (k == kminBlock) &
                            .or. (k == kmaxBlock) )

     if (.not.onBlockBoundaryCell) then
          call Driver_abortFlash ('[thsc_traceBlockRays3DRec] ERROR: ray not in a block boundary cell')
     end if

     xminCell = thsc_cellEdges (i  ,1)
     xmaxCell = thsc_cellEdges (i+1,1)
     yminCell = thsc_cellEdges (j  ,2)
     ymaxCell = thsc_cellEdges (j+1,2)
     zminCell = thsc_cellEdges (k  ,3)
     zmaxCell = thsc_cellEdges (k+1,3)

     dist2minX = abs (xminCell - rayX)
     dist2maxX = abs (xmaxCell - rayX)
     dist2minY = abs (yminCell - rayY)
     dist2maxY = abs (ymaxCell - rayY)
     dist2minZ = abs (zminCell - rayZ)
     dist2maxZ = abs (zmaxCell - rayZ)

     cellFaceMinX = (dist2minX <= cellWallThicknessHalf)
     cellFaceMaxX = (dist2maxX <= cellWallThicknessHalf)
     cellFaceMinY = (dist2minY <= cellWallThicknessHalf)
     cellFaceMaxY = (dist2maxY <= cellWallThicknessHalf)
     cellFaceMinZ = (dist2minZ <= cellWallThicknessHalf)
     cellFaceMaxZ = (dist2maxZ <= cellWallThicknessHalf)
!
!
!     ...Make sure the ray is also properly nudged into the corresponding cell.
!
!
     if (cellFaceMinX) rayX = xminCell + cellWallThicknessHalf
     if (cellFaceMaxX) rayX = xmaxCell - cellWallThicknessHalf
     if (cellFaceMinY) rayY = yminCell + cellWallThicknessHalf
     if (cellFaceMaxY) rayY = ymaxCell - cellWallThicknessHalf
     if (cellFaceMinZ) rayZ = zminCell + cellWallThicknessHalf
     if (cellFaceMaxZ) rayZ = zmaxCell - cellWallThicknessHalf

     velXeq0 = (velX == 0.0)
     velYeq0 = (velY == 0.0)
     velZeq0 = (velZ == 0.0)

     stationaryRay = (velXeq0 .and. velYeq0 .and. velZeq0)

     if (stationaryRay) then
         call Driver_abortFlash ('[thsc_traceBlockRays3DRec] ERROR: stationary ray at a block face boundary')
     end if
!
!
!     ...Calculate the electron density and the electron temperature at the current ray
!        position in the (i,j,k) cell. These are calculated via interpolation from the
!        corresponding gradient values. If either of these values become zero or negative,
!        the calculation must be stopped.
!
!
     centerCellX = thsc_cellCenters (i,1)
     centerCellY = thsc_cellCenters (j,2)
     centerCellZ = thsc_cellCenters (k,3)
     centerNele  = thsc_cellNele     (  i,j,k)
     centerTele  = thsc_cellTele     (  i,j,k)
     gradNeleX   = thsc_cellGradNele (1,i,j,k)
     gradNeleY   = thsc_cellGradNele (2,i,j,k)
     gradNeleZ   = thsc_cellGradNele (3,i,j,k)
     gradTeleX   = thsc_cellGradTele (1,i,j,k)
     gradTeleY   = thsc_cellGradTele (2,i,j,k)
     gradTeleZ   = thsc_cellGradTele (3,i,j,k)

     distX   = rayX - centerCellX
     distY   = rayY - centerCellY
     distZ   = rayZ - centerCellZ
     Nele    = centerNele  +  gradNeleX * distX  +  gradNeleY * distY  +  gradNeleZ * distZ
     Tele    = centerTele  +  gradTeleX * distX  +  gradTeleY * distY  +  gradTeleZ * distZ

     if (Nele <= 0.0) then
         call Driver_abortFlash ('[thsc_traceBlockRays3DRec] ERROR: Nele <= 0 for a cell (initial)')
     end if

     if (Tele <= 0.0) then
         call Driver_abortFlash ('[thsc_traceBlockRays3DRec] ERROR: Tele <= 0 for a cell (initial)')
     end if
!
!
!     ...If the ray is initiating its tracing through the domain (indicated by a negative
!        beam ID number), adjust the initial velocity components according to the initial
!        electron number density encountered. If it is greater than the critical density,
!        the ray will reflect and not enter the domain.
!
!
     if (rayBeam < 0) then                                     ! is ray about to enter domain?
         vnewFactor = 1.0 - Nele * rayCritDensInv              ! the adjustment factor (square)
         if (vnewFactor > 0.0) then                            ! ray will enter domain
             vnewFactor = sqrt (vnewFactor)                    ! the adjustment factor
             velX = velX * vnewFactor                          ! new velocity component
             velY = velY * vnewFactor                          ! new velocity component
             velZ = velZ * vnewFactor                          ! new velocity component
             thsc_rays (TRAY_BEAM,ray) = abs (rayBeam)         ! ray is in domain as of now
         else
             thsc_rays (TRAY_BEAM,ray) = abs (rayBeam)         ! mark ray as having touched domain
             thsc_rays (TRAY_BLCK,ray) = real (NONEXISTENT)    ! but ceases to exist
             cycle                                             ! take next ray
         end if
     end if
!
!
!     ...We are ready to follow the ray's path through all the cells of the current
!        block. The current cell indices (i,j,k) and the previous cell indices (ip,jp,kp)
!        will be updated as we move through the block.
!
!
!-------------------- Loop following ray through cells in block --------------------------------------------
!
!
     do                                ! indefinite loop through the block cells
                                       ! will be broken (exit) by the various conditions
                                       ! of the ray (no power, out of domain, etc)

        xminCell    = thsc_cellEdges   (i  ,1)
        xmaxCell    = thsc_cellEdges   (i+1,1)
        yminCell    = thsc_cellEdges   (j  ,2)
        ymaxCell    = thsc_cellEdges   (j+1,2)
        zminCell    = thsc_cellEdges   (k  ,3)
        zmaxCell    = thsc_cellEdges   (k+1,3)

        cellZbar    = thsc_cellZbar    (i,j,k)
        cellDensity = thsc_cellDensity (i,j,k)
        cellMass    = cellDensity * cellVolume
!
!
!     ...The ray is being refracted through the cell. We have to follow its path through
!        the cell (i,j,k) and determine its exit cell. At that point the previous cell
!        becomes simply the current cell, that is cell (ip,jp,kp) = cell (i,j,k) and
!        the loop is closed. Solve next the quadratic (parabolic) time equations to find out
!        when the ray will hit the next cell face.
!
!
        if (deflectRays) then
            accX = - c2div2nc * gradNeleX               ! acceleration in x-direction
            accY = - c2div2nc * gradNeleY               ! acceleration in y-direction
            accZ = - c2div2nc * gradNeleZ               ! acceleration in z-direction
        else
            accX = 0.0                                  !
            accY = 0.0                                  ! rays are not deflected
            accZ = 0.0                                  !
        end if

        timeX = thsc_time2FacesParabolicPath1D (rayX, velX, accX, xminCell, xmaxCell, thsc_infiniteTime)
        timeY = thsc_time2FacesParabolicPath1D (rayY, velY, accY, yminCell, ymaxCell, thsc_infiniteTime)
        timeZ = thsc_time2FacesParabolicPath1D (rayZ, velZ, accZ, zminCell, zmaxCell, thsc_infiniteTime)

        crossTime = min (timeX,timeY,timeZ)

        if (crossTime == thsc_infiniteTime .or. crossTime == 0.0) then
            call Driver_abortFlash ('[thsc_traceBlockRays3DRec] ERROR: infinite/zero crossing time for a cell')
        end if

        crossTimeHalf = 0.5 * crossTime
!
!
!     ...If requested, count the laser (I) and detector (S) rays entering the current cell or record
!        the ray/cell info into the Thomson spectrum building arrays. If the current cell has been
!        identified as an interaction region (IR) cell and if the current ray is a laser ray, compute
!        from the velocity, acceleration and crossing time the parabolic distance the ray travelled
!        inside the cell. This length is needed to compute the Thomson spectrum contribution from this
!        cell.
!
!
        if (countRays) then
            cellRayCount (i,j,k,rayType) = cellRayCount (i,j,k,rayType) + 1
        end if

        if (recordSpectrumRays) then
            tagIR = cellRayCount (i,j,k,1)    ! if this is > 0, then we have an interaction region cell
            if (tagIR > 0) then

                if (rayType == laserRay) then
                    length = thsc_parabolicPathLength3D (velX, velY, velZ, accX, accY, accZ, crossTime)
                else
                    length = 0.0    ! dummy value for detector rays
                end if

                !$omp critical
                      call thsc_recordSpectrumRay (tagIR, rayType, rayPower, velX, velY, velZ, length)
                !$omp end critical

                recordSpectrumCell = .not. thsc_cellIRstored (tagIR)
                if (recordSpectrumCell) then

                    call thsc_recordSpectrumCell (tagIR,                        &   ! interaction region cell tag
                                                  thsc_cellNele      (i,j,k),   &   ! cell Nele
                                                  blockData (TELE_VAR,i,j,k),   &   ! cell Tele
                                                  blockData (TION_VAR,i,j,k),   &   ! cell Tion
                                                  centerCellX,                  &   ! cell center x-coordinate
                                                  centerCellY,                  &   ! cell center y-coordinate
                                                  centerCellZ,                  &   ! cell center z-coordinate
                                                  blockData (VELX_VAR,i,j,k),   &   ! cell bulk velocity
                                                  blockData (VELY_VAR,i,j,k),   &   ! cell bulk velocity
                                                  blockData (VELZ_VAR,i,j,k),   &   ! cell bulk velocity
                                                  blockData (:,i,j,k)           )   ! cell state vector

                    thsc_cellIRstored (tagIR) = .true.
                end if
            end if
        end if
!
!
!     ...We found a reasonable crossing time to a particular cell face plane. If energy deposition
!        has been requested, calculate the power deposition as the ray traverses the cell. The simple
!        way to do this is to just consider the time the ray spends in the cell, which assumes a
!        cell average inverse Bremsstrahlungsrate. The more sophisticated way considers Bremsstrahlungsrate
!        variations inside the cell using electron temperature and number density gradients. This is
!        done by evaluating an integral using the initial (before crossing) velocities. The method
!        of integral evaluation is Gaussian Quadrature with weight function equal to 1. The associated
!        orthogonal polynomials are the Legendre Polynomials.
!
!
        if (depositEnergy .or. powerLossRays) then

            if (thsc_cellTimeEnergyDeposition) then

                lnLambda = thsc_CoulombFactor (cellZbar,            &
                                               thsc_electronCharge, &
                                               thsc_Boltzmann,      &
                                               centerTele,          &
                                               centerNele           )

                nu = thsc_inverseBremsstrahlungRate (cellZbar,            &
                                                     thsc_electronCharge, &
                                                     thsc_electronMass,   &
                                                     thsc_Boltzmann,      &
                                                     centerTele,          &
                                                     centerNele,          &
                                                     rayCritDens,         &
                                                     lnLambda             )

                integral = nu * crossTime

            else

                lnLambda = thsc_CoulombFactor (cellZbar,            &
                                               thsc_electronCharge, &
                                               thsc_Boltzmann,      &
                                               Tele,                &
                                               Nele                 )

                nu = thsc_inverseBremsstrahlungRate (cellZbar,            &
                                                     thsc_electronCharge, &
                                                     thsc_electronMass,   &
                                                     thsc_Boltzmann,      &
                                                     Tele,                &
                                                     Nele,                &
                                                     rayCritDens,         &
                                                     lnLambda             )

                U =   (     velX * gradNeleX +      velY * gradNeleY +      velZ * gradNeleZ) / Nele
                W =   (     velX * gradTeleX +      velY * gradTeleY +      velZ * gradTeleZ) / Tele
                R = - (gradNeleX * gradNeleX + gradNeleY * gradNeleY + gradNeleZ * gradNeleZ) * c2div4nc / Nele
                S = - (gradNeleX * gradTeleX + gradNeleY * gradTeleY + gradNeleZ * gradTeleZ) * c2div4nc / Tele
                a = GaussianRoot1 * crossTimeHalf
                b = a * a
                c = 1.0 + U * a + R * b
                d = sqrt (1.0 + W * a + S * b)
                integral = c * c / (d * d * d)
                a = GaussianRoot2 * crossTimeHalf
                b = a * a
                c = 1.0 + U * a + R * b
                d = sqrt (1.0 + W * a + S * b)
                integral = integral + c * c / (d * d * d)
                integral = integral * nu * crossTimeHalf
            end if

            powerLossFactor = exp (-integral)

            if (depositEnergy) then
                cellPower  = rayPower * (1.0 - powerLossFactor)
                cellEnergy = cellPower * timeStep
                cellEnergyDepot (i,j,k) = cellEnergyDepot (i,j,k) + cellEnergy / cellMass
            end if

            if (powerLossRays) then
                rayPower = rayPower * powerLossFactor
            end if

        end if
!
!
!     ...Calculate the new ray position and velocities and check, if the ray crosses
!        a cell face.
!
!
        rayX = rayX + (velX + accX * crossTimeHalf) * crossTime
        rayY = rayY + (velY + accY * crossTimeHalf) * crossTime
        rayZ = rayZ + (velZ + accZ * crossTimeHalf) * crossTime

        dist2minX = abs (xminCell - rayX)
        dist2maxX = abs (xmaxCell - rayX)
        dist2minY = abs (yminCell - rayY)
        dist2maxY = abs (ymaxCell - rayY)
        dist2minZ = abs (zminCell - rayZ)
        dist2maxZ = abs (zmaxCell - rayZ)

        minDistance = min (dist2minX, dist2maxX, &
                           dist2minY, dist2maxY, &
                           dist2minZ, dist2maxZ)

        if (minDistance > cellWallThicknessHalf) then
            call Driver_abortFlash ('[thsc_traceBlockRays3DRec] ERROR: ray too far away from cell face')
        end if

        cellFaceMinX = (dist2minX <= cellWallThicknessHalf)
        cellFaceMaxX = (dist2maxX <= cellWallThicknessHalf)
        cellFaceMinY = (dist2minY <= cellWallThicknessHalf)
        cellFaceMaxY = (dist2maxY <= cellWallThicknessHalf)
        cellFaceMinZ = (dist2minZ <= cellWallThicknessHalf)
        cellFaceMaxZ = (dist2maxZ <= cellWallThicknessHalf)

        velX = velX + accX * crossTime
        velY = velY + accY * crossTime
        velZ = velZ + accZ * crossTime

        velXgt0 = (velX  > 0.0)
        velXeq0 = (velX == 0.0)
        velXlt0 = (velX  < 0.0)
        velYgt0 = (velY  > 0.0)
        velYeq0 = (velY == 0.0)
        velYlt0 = (velY  < 0.0)
        velZgt0 = (velZ  > 0.0)
        velZeq0 = (velZ == 0.0)
        velZlt0 = (velZ  < 0.0)

        stationaryRay = velXeq0 .and. velYeq0 .and. velZeq0

        if (stationaryRay) then
            write (*,*) ' stationary ray detected! Removing it from list ... '
            thsc_rays (TRAY_BLCK,ray) = real (NONEXISTENT)
            exit
        end if
!
!
!     ...Calculate the cell indices of the new cell where the ray moves into. Again, the ray
!        is (at least) on one of the six faces and moves into the next cell from the current
!        cell, which becomes cell (ip,jp,kp). The ray can be on:
!
!                       1 cell face  -> within the cell face
!                       2 cell faces -> on the edge between the cell faces
!                       3 cell faces -> in the corner defined by the three cell faces
!
!        The goal here is now to determine into which cell (i,j,k) the ray will go. Cell (i,j,k)
!        will in most of the cases be different from cell (ip,jp,kp), but occasionally both cells
!        can remain identical. If the ray's position is considered to be close to a face and it
!        is certain that the ray will cross that face, the ray is forced (temporarily) to be
!        exactly on that face. This is done in order to calculate the correct refraction
!        properties of the ray, if needed. The nudging value(s) and their directions to keep
!        the ray in the current cell are also set here.
!
!        The variables 'cross(X,Y,Z)' indicate, if the ray crosses the corresponding cell boundaries
!        and Snell's law has to be applied to the X,Y,Z components of the ray's velocity in case of
!        refraction. Note, that if at least one of the 'cross(X,Y,Z)' is true, then the ray crosses
!        a cell boundary from cell (ip,jp,kp) to cell (i,j,k).
!
!
        ip = i
        jp = j
        kp = k

        crossX = .false.
        crossY = .false.
        crossZ = .false.

        nudgeX = 0.0
        nudgeY = 0.0
        nudgeZ = 0.0

        if (cellFaceMinX) then
            rayX   = xminCell
            nudgeX = + cellWallThicknessHalf
            if (velXlt0) then
                i = i - 1
                crossX = .true.
            end if
        else if (cellFaceMaxX) then
            rayX   = xmaxCell
            nudgeX = - cellWallThicknessHalf
            if (velXgt0) then
                i = i + 1
                crossX = .true.
            end if
        end if

        if (cellFaceMinY) then
            rayY   = yminCell
            nudgeY = + cellWallThicknessHalf
            if (velYlt0) then
                j = j - 1
                crossY = .true.
            end if
        else if (cellFaceMaxY) then
            rayY   = ymaxCell
            nudgeY = - cellWallThicknessHalf
            if (velYgt0) then
                j = j + 1
                crossY = .true.
            end if
        end if

        if (cellFaceMinZ) then
            rayZ   = zminCell
            nudgeZ = + cellWallThicknessHalf
            if (velZlt0) then
                k = k - 1
                crossZ = .true.
            end if
        else if (cellFaceMaxZ) then
            rayZ   = zmaxCell
            nudgeZ = - cellWallThicknessHalf
            if (velZgt0) then
                k = k + 1
                crossZ = .true.
            end if
        end if
!
!
!     ...At this stage, the ray situation is as follows:
!
!                                     ---------- ----------
!                                   /|         /|         /|
!                                  / |        / |        / |
!                                  ---------- ----------   |          P = previous ray position
!                                 |  |       |  |       |  |
!                                 | P|    *  | N|    +  |  |          N = current ray position
!                                 |  /       |  /       |  /
!                                 | /        | /        | /         *,+ = cell centers
!                                 |/ip,jp,kp |/  i,j,k  |/
!                                  ---------- ----------
!
!        The new target cell (i,j,k) is not final yet. It depends on the outcome of Snell's law and
!        the block face boundary conditions. Check first, if a block face reflection needs to be honored.
!        After that, check if Snell's law needs to be applied to find the new velocity components.
!        For this we need to know the number of electrons in the previous old cell and the new cell
!        right at the current boundary. Again this is calculated via interpolation from the gradient
!        values. If the ray reflects, the new target cell is updated and the corresponding velocity
!        component is inverted. If the ray still crosses a cell boundary, determine the proper
!        nudging for the ray and calculate the new nudged ray positions.
!
!
        blockFaceMinX = (rayX == xminBlock)
        blockFaceMaxX = (rayX == xmaxBlock)
        blockFaceMinY = (rayY == yminBlock)
        blockFaceMaxY = (rayY == ymaxBlock)
        blockFaceMinZ = (rayZ == zminBlock)
        blockFaceMaxZ = (rayZ == zmaxBlock)

        reflectX =     (blockFaceMinX .and. blockReflectMinX .and. velXlt0) &
                  .or. (blockFaceMaxX .and. blockReflectMaxX .and. velXgt0)
        reflectY =     (blockFaceMinY .and. blockReflectMinY .and. velYlt0) &
                  .or. (blockFaceMaxY .and. blockReflectMaxY .and. velYgt0)
        reflectZ =     (blockFaceMinZ .and. blockReflectMinZ .and. velZlt0) &
                  .or. (blockFaceMaxZ .and. blockReflectMaxZ .and. velZgt0)

        rayCrossesBoundaryX = (.not.reflectX .and. crossX)
        rayCrossesBoundaryY = (.not.reflectY .and. crossY)
        rayCrossesBoundaryZ = (.not.reflectZ .and. crossZ)

        if (rayCrossesBoundaryX .or. rayCrossesBoundaryY .or. rayCrossesBoundaryZ) then

            centerNeleOld = centerNele                          ! for cell (ip,jp,kp) at center *
            gradNeleXOld  = gradNeleX                           ! for cell (ip,jp,kp) at center *
            gradNeleYOld  = gradNeleY                           ! for cell (ip,jp,kp) at center *
            gradNeleZOld  = gradNeleZ                           ! for cell (ip,jp,kp) at center *
            distXOld      = rayX - centerCellX                  ! for cell (ip,jp,kp) at position N
            distYOld      = rayY - centerCellY                  ! for cell (ip,jp,kp) at position N
            distZOld      = rayZ - centerCellZ                  ! for cell (ip,jp,kp) at position N
            centerNele    = thsc_cellNele     (  i,j,k)         ! for cell (i ,j ,k ) at center +
            gradNeleX     = thsc_cellGradNele (1,i,j,k)         ! for cell (i ,j ,k ) at center +
            gradNeleY     = thsc_cellGradNele (2,i,j,k)         ! for cell (i ,j ,k ) at center +
            gradNeleZ     = thsc_cellGradNele (3,i,j,k)         ! for cell (i ,j ,k ) at center +
            distX         = rayX - thsc_cellCenters (i,1)       ! for cell (i ,j ,k ) at position N
            distY         = rayY - thsc_cellCenters (j,2)       ! for cell (i ,j ,k ) at position N
            distZ         = rayZ - thsc_cellCenters (k,3)       ! for cell (i ,j ,k ) at position N

            NeleOld = centerNeleOld + gradNeleXOld * distXOld &
                                    + gradNeleYOld * distYOld &
                                    + gradNeleZOld * distZOld

            Nele    = centerNele    + gradNeleX    * distX    &
                                    + gradNeleY    * distY    &
                                    + gradNeleZ    * distZ

            if (NeleOld <= 0.0) then
                call Driver_abortFlash ('[thsc_traceBlockRays3DRec] ERROR: NeleOld < 0 for a cell (Snell)')
            end if

            if (Nele <= 0.0) then
                call Driver_abortFlash ('[thsc_traceBlockRays3DRec] ERROR: Nele <= 0 for a cell (Snell)')
            end if

            if (rayCrossesBoundaryX) then
                vNewSqr  = velX * velX + (NeleOld - Nele) * c2div1nc
                reflectX = vNewSqr < 0.0
                if (.not.reflectX) then
                     velX = sign (1.,velX) * sqrt (vNewSqr)
                end if
            end if

            if (rayCrossesBoundaryY) then
                vNewSqr  = velY * velY + (NeleOld - Nele) * c2div1nc
                reflectY = vNewSqr < 0.0
                if (.not.reflectY) then
                     velY = sign (1.,velY) * sqrt (vNewSqr)
                end if
            end if

            if (rayCrossesBoundaryZ) then
                vNewSqr  = velZ * velZ + (NeleOld - Nele) * c2div1nc
                reflectZ = vNewSqr < 0.0
                if (.not.reflectZ) then
                     velZ = sign (1.,velZ) * sqrt (vNewSqr)
                end if
            end if

        end if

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

        rayX = rayX + nudgeX
        rayY = rayY + nudgeY
        rayZ = rayZ + nudgeZ

        newCell = (crossX .or. crossY .or. crossZ)
!
!
!     ...We are now sure about the target cell. Check, if the target cell (i,j,k) is still within the block.
!        If it is, we have to calculate the new electron density and the new electron temperature where
!        the ray is located in the target cell. If the target cell is not within the block, check if the ray
!        coordinates are still within the defined domain. If not, store its latest data and mark it as
!        nonexistent. If the ray is still within the domain boundaries, exit the current block loop.
!
!
        inBlock =      (i >= iminBlock) &
                 .and. (i <= imaxBlock) &
                 .and. (j >= jminBlock) &
                 .and. (j <= jmaxBlock) &
                 .and. (k >= kminBlock) &
                 .and. (k <= kmaxBlock)

        if (inBlock) then

            centerCellX = thsc_cellCenters (i,1)
            centerCellY = thsc_cellCenters (j,2)
            centerCellZ = thsc_cellCenters (k,3)
            centerNele  = thsc_cellNele     (  i,j,k)
            centerTele  = thsc_cellTele     (  i,j,k)
            gradNeleX   = thsc_cellGradNele (1,i,j,k)
            gradNeleY   = thsc_cellGradNele (2,i,j,k)
            gradNeleZ   = thsc_cellGradNele (3,i,j,k)
            gradTeleX   = thsc_cellGradTele (1,i,j,k)
            gradTeleY   = thsc_cellGradTele (2,i,j,k)
            gradTeleZ   = thsc_cellGradTele (3,i,j,k)

            distX   = rayX - centerCellX
            distY   = rayY - centerCellY
            distZ   = rayZ - centerCellZ
            Nele    = centerNele  +  gradNeleX * distX  +  gradNeleY * distY  +  gradNeleZ * distZ
            Tele    = centerTele  +  gradTeleX * distX  +  gradTeleY * distY  +  gradTeleZ * distZ

            if (Nele <= 0.0) then
                call Driver_abortFlash ('[thsc_traceBlockRays3DRec] ERROR: Nele <= 0 for a cell (target)')
            end if

            if (Tele <= 0.0) then
                call Driver_abortFlash ('[thsc_traceBlockRays3DRec] ERROR: Tele <= 0 for a cell (target)')
            end if

        else

            thsc_rays (TRAY_POSX,ray) = rayX
            thsc_rays (TRAY_POSY,ray) = rayY
            thsc_rays (TRAY_POSZ,ray) = rayZ
            thsc_rays (TRAY_VELX,ray) = velX
            thsc_rays (TRAY_VELY,ray) = velY
            thsc_rays (TRAY_VELZ,ray) = velZ
            thsc_rays (TRAY_POWR,ray) = rayPower

            inDomain =      (rayX > thsc_domainXmin) &
                      .and. (rayX < thsc_domainXmax) &
                      .and. (rayY > thsc_domainYmin) &
                      .and. (rayY < thsc_domainYmax) &
                      .and. (rayZ > thsc_domainZmin) &
                      .and. (rayZ < thsc_domainZmax)

            if (.not.inDomain) then
                 thsc_rays (TRAY_POSX,ray) = rayX - nudgeX             ! undo the nudging
                 thsc_rays (TRAY_POSY,ray) = rayY - nudgeY             ! since it is not
                 thsc_rays (TRAY_POSZ,ray) = rayZ - nudgeZ             ! needed anymore
                 thsc_rays (TRAY_BLCK,ray) = real (NONEXISTENT)
                 thsc_energyOutTimeStep   = thsc_energyOutTimeStep + rayPower * timeStep
            end if
     
            exit

        end if
!
!
!-------------------- End loop following ray through cells in block --------------------------------------------
!
!
     end do
!
!
!     ...Consider next ray.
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
end subroutine thsc_traceBlockRays3DRec


! write (*,*) ' velX     = ',velX
! write (*,*) ' velY     = ',velY
! write (*,*) ' velZ     = ',velZ
! write (*,*) ' rayPower = ',rayPower
! if (ray == 1) then
!     write (*,*) ' rayCritDens = ',rayCritDens
! end if
