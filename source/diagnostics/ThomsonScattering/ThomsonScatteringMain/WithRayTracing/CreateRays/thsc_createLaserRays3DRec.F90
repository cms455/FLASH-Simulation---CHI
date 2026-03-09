!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/CreateRays/thsc_createLaserRays3DRec
!!
!! NAME
!!
!!  thsc_createLaserRays3DRec
!!
!! SYNOPSIS
!!
!!  call thsc_createLaserRays3DRec (integer, intent (in) :: laserBeam, 
!!                                  integer, intent (in) :: blockCount,
!!                                  integer, intent (in) :: blockList (:),
!!                                  real,    intent (in) :: timeStep,
!!                                  real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Generates Thomson scattering laser rays for a specific laser beam and places them in their initial
!!  blocks for those geometries consisting formally of 3D rectangular grids (cartesian). On exit,
!!  laser rays hitting the domain boundary have been generated for the current processor. Their block
!!  IDs are not ordered because the rays are generated statistically inside the beam.
!!
!! ARGUMENTS
!!
!!  laserBeam      : the laser beam ID
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!  timeStep       : current timestep value
!!  timeSimulation : current simulation time
!!
!! NOTES
!!
!!***

subroutine thsc_createLaserRays3DRec (laserBeam, blockCount, blockList, timeStep, timeSimulation)

  use Driver_interface,               ONLY : Driver_abortFlash
 
  use Grid_interface,                 ONLY : Grid_getBlkBC,      &
                                             Grid_getBlkBoundBox

  use thsc_interface,                 ONLY : thsc_beam3DGridPoints, &
                                             thsc_beam3DGridWeight, &
                                             thsc_computeBeamPower
                                           
  use thsc_beamCrossSectionFunctions, ONLY : thsc_beamCrossSectionWeight
  
  use ThomsonScattering_data,         ONLY : thsc_laserBeams,         &
                                             thsc_cellWallThickness,  &
                                             thsc_domainErrorMarginX, &
                                             thsc_domainErrorMarginY, &
                                             thsc_domainErrorMarginZ, &
                                             thsc_domainXmax,         &
                                             thsc_domainXmin,         &
                                             thsc_domainYmax,         &
                                             thsc_domainYmin,         &
                                             thsc_domainZmax,         &
                                             thsc_domainZmin,         &
                                             thsc_electronCharge,     &
                                             thsc_electronMass,       &
                                             thsc_globalMe,           &
                                             thsc_maxRayCount,        &
                                             thsc_rayCount,           &
                                             thsc_rays,               &
                                             thsc_rayZeroPower,       &
                                             thsc_speedOfLight
  
  implicit none

#include "ThomsonScattering.h"
#include "constants.h"

  integer, intent (in) :: laserBeam
  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeStep
  real,    intent (in) :: timeSimulation

  character (len = BEAM_STRING_LENGTH) :: functionType

  logical :: beamActive
  logical :: blockFaceMinX, blockFaceMaxX
  logical :: blockFaceMinY, blockFaceMaxY
  logical :: blockFaceMinZ, blockFaceMaxZ
  logical :: blockReflectMinX, blockReflectMaxX
  logical :: blockReflectMinY, blockReflectMaxY
  logical :: blockReflectMinZ, blockReflectMaxZ
  logical :: inBlock
  logical :: moreGridPoints
  logical :: onDomainFace
  logical :: parallel2XYplane
  logical :: parallel2XZplane
  logical :: parallel2YZplane
  logical :: proceed
  logical :: rayNotOnBoundary, rayReflects
  logical :: startGrid
  logical :: xmaxLimit, ymaxLimit, zmaxLimit
  logical :: xminLimit, yminLimit, zminLimit

  integer :: block, blockID
  integer :: n
  integer :: numberOfRays, numberOfGridPoints
  integer :: pulseNumber
  integer :: seed
  integer :: usedGridPoints

  real    :: beamAspectRatio
  real    :: beamCriticalDensity
  real    :: beamPower
  real    :: cellWallThicknessHalf
  real    :: compDomainXmin, compDomainXmax
  real    :: compDomainYmin, compDomainYmax
  real    :: compDomainZmin, compDomainZmax
  real    :: criticalDensityFactor
  real    :: distToFaceMinX, distToFaceMinY, distToFaceMinZ
  real    :: distToFaceMaxX, distToFaceMaxY, distToFaceMaxZ
  real    :: eTx, eTy, eLx, eLy
  real    :: frequency
  real    :: gaussianCenterMajor, gaussianCenterMinor
  real    :: gaussianExponent
  real    :: gaussianRadiusMajor, gaussianRadiusMinor
  real    :: gridWeight, gridWeightInv
  real    :: lensX, lensY, lensZ
  real    :: Lx, Ly, Lz
  real    :: magnifyT2L
  real    :: powerFraction
  real    :: Px, Py, Pz
  real    :: rayPower, raySpeed, rayWeight
  real    :: rayX, rayY, rayZ
  real    :: RsizeInv
  real    :: Rx, Ry, Rz
  real    :: RxInv, RyInv, RzInv
  real    :: targetSemiAxisMajor, targetSemiAxisMinor
  real    :: targetX, targetY, targetZ
  real    :: Tx, Ty, Tz
  real    :: u1x, u1y, u1z
  real    :: u2x, u2y, u2z
  real    :: uRx, uRy, uRz
  real    :: userDomainXmin, userDomainXmax
  real    :: userDomainYmin, userDomainYmax
  real    :: userDomainZmin, userDomainZmax
  real    :: velX, velY, velZ
  real    :: w, wtest, wNotValid
  real    :: xminBlock, yminBlock, zminBlock
  real    :: xmaxBlock, ymaxBlock, zmaxBlock

  integer :: faces  (LOW:HIGH,1:MDIM)
  real    :: bndBox (LOW:HIGH,1:MDIM)

  real,    allocatable :: xGrid         (:)
  real,    allocatable :: yGrid         (:)
  integer, allocatable :: blockBoundary (:,:)
  real,    allocatable :: blockBndBox   (:,:)
!
!
!     ...Allocate arrays for holding the beam grid points.
!
!
  allocate (xGrid (1:BEAM_GRID_ARRAYSIZE))
  allocate (yGrid (1:BEAM_GRID_ARRAYSIZE))
!
!
!     ...In order to avoid repeated calls to the grid get bounding box and boundary
!        condition function inside the innermost loop for each ray, we determine the
!        bounding box and boundary conditions for each block beforehand and store
!        this info away for future reference.
!
!
  allocate (blockBndBox   (1:6,1:blockCount))
  allocate (blockBoundary (1:6,1:blockCount))

  do block = 1, blockCount

     blockID = blockList (block)

     call Grid_getBlkBC       (blockID, faces)
     call Grid_getBlkBoundBox (blockID, bndBox)

     blockBndBox   (1,block) = bndBox (LOW ,IAXIS)
     blockBndBox   (2,block) = bndBox (HIGH,IAXIS)
     blockBndBox   (3,block) = bndBox (LOW ,JAXIS)
     blockBndBox   (4,block) = bndBox (HIGH,JAXIS)
     blockBndBox   (5,block) = bndBox (LOW ,KAXIS)
     blockBndBox   (6,block) = bndBox (HIGH,KAXIS)

     blockBoundary (1,block) = faces  (LOW ,IAXIS)
     blockBoundary (2,block) = faces  (HIGH,IAXIS)
     blockBoundary (3,block) = faces  (LOW ,JAXIS)
     blockBoundary (4,block) = faces  (HIGH,JAXIS)
     blockBoundary (5,block) = faces  (LOW ,KAXIS)
     blockBoundary (6,block) = faces  (HIGH,KAXIS)

  end do
!
!
!     ...Set the computational domain boundaries. These will be used to decide, whether
!        rays hit the domain boundaries. The computational domain is slightly larger
!        in each dimensional direction to allow for computational rounding errors. Usage
!        of the user defined domain only results in potential loss of rays due to boundary
!        misses.
!
!
  userDomainXmin = thsc_domainXmin
  userDomainXmax = thsc_domainXmax
  userDomainYmin = thsc_domainYmin
  userDomainYmax = thsc_domainYmax
  userDomainZmin = thsc_domainZmin
  userDomainZmax = thsc_domainZmax

  compDomainXmin = thsc_domainXmin - thsc_domainErrorMarginX
  compDomainXmax = thsc_domainXmax + thsc_domainErrorMarginX
  compDomainYmin = thsc_domainYmin - thsc_domainErrorMarginY
  compDomainYmax = thsc_domainYmax + thsc_domainErrorMarginY
  compDomainZmin = thsc_domainZmin - thsc_domainErrorMarginZ
  compDomainZmax = thsc_domainZmax + thsc_domainErrorMarginZ
!
!
!     ...Set some extra needed data.
!
!
  criticalDensityFactor = thsc_electronMass * PI / (thsc_electronCharge * thsc_electronCharge)
  cellWallThicknessHalf = 0.5 * thsc_cellWallThickness
!
!
!     ...The laser beam is considered to be active, if it still contains all its rays,
!        its total number of rays fits into ray memory and its power is such that it will
!        produce on average rays that are considered to have power above the ray zero power
!        threshold.
!
!
  numberOfRays = thsc_laserBeams (laserBeam) % numberOfRays
  pulseNumber  = thsc_laserBeams (laserBeam) % pulseNumber

  call thsc_computeBeamPower (timeStep, timeSimulation, pulseNumber,   beamPower)

  beamActive =       (numberOfRays                 >  0                                      ) &
               .and. (thsc_rayCount + numberOfRays <= thsc_maxRayCount                       ) &
               .and. (beamPower                    >  real (numberOfRays) * thsc_rayZeroPower)

  if (beamActive) then

      frequency           = thsc_laserBeams (laserBeam) % frequency
      functionType        = thsc_laserBeams (laserBeam) % crossSectionFunctionType
      gaussianCenterMajor = thsc_laserBeams (laserBeam) % gaussianCenterMajor
      gaussianCenterMinor = thsc_laserBeams (laserBeam) % gaussianCenterMinor
      gaussianExponent    = thsc_laserBeams (laserBeam) % gaussianExponent
      gaussianRadiusMajor = thsc_laserBeams (laserBeam) % gaussianRadiusMajor
      gaussianRadiusMinor = thsc_laserBeams (laserBeam) % gaussianRadiusMinor
      lensX               = thsc_laserBeams (laserBeam) % lensX
      lensY               = thsc_laserBeams (laserBeam) % lensY
      lensZ               = thsc_laserBeams (laserBeam) % lensZ
      magnifyT2L          = thsc_laserBeams (laserBeam) % target2LensMagnification
      seed                = thsc_laserBeams (laserBeam) % gridSeed
      targetSemiAxisMajor = thsc_laserBeams (laserBeam) % targetSemiAxisMajor
      targetSemiAxisMinor = thsc_laserBeams (laserBeam) % targetSemiAxisMinor
      targetX             = thsc_laserBeams (laserBeam) % targetX
      targetY             = thsc_laserBeams (laserBeam) % targetY
      targetZ             = thsc_laserBeams (laserBeam) % targetZ
      u1x                 = thsc_laserBeams (laserBeam) % semiAxisUnitMajorX
      u1y                 = thsc_laserBeams (laserBeam) % semiAxisUnitMajorY
      u1z                 = thsc_laserBeams (laserBeam) % semiAxisUnitMajorZ
      u2x                 = thsc_laserBeams (laserBeam) % semiAxisUnitMinorX
      u2y                 = thsc_laserBeams (laserBeam) % semiAxisUnitMinorY
      u2z                 = thsc_laserBeams (laserBeam) % semiAxisUnitMinorZ

      beamAspectRatio     = targetSemiAxisMajor / targetSemiAxisMinor
      beamCriticalDensity = criticalDensityFactor * frequency * frequency
!
!
!     ...Get the proper grid weight. In case of statistical grids, the grid weight has
!        to be recalculated every time step.
!
!
      call thsc_beam3DGridWeight (targetSemiAxisMajor,            &
                                  targetSemiAxisMinor,            &
                                  functionType,                   &
                                  gaussianExponent,               &
                                  gaussianRadiusMajor,            &
                                  gaussianRadiusMinor,            &
                                  gaussianCenterMajor,            &
                                  gaussianCenterMinor,            &
                                  seed,                           &
                                  numberOfRays,                   &
                                                       gridWeight )

      gridWeightInv = 1.0 / gridWeight
!
!
!     ...Create all rays for the current laser beam. This is done by looping over all possible
!        grid points in both the target and lens areas.
!
!        For each ray we obtain a global x,y,z position for both the lens and target area.
!        The ray can be represented by a vector 'R' with tail point 'L' on the lens and head
!        point 'T' at the target. It therefore lays on a line in 3D, given by the following
!        parametric line vector equation:
!
!                                      P = L + w * R
!                                        = L + w * (T - L)
!
!        where 'w' is a real parameter that can attain all possible values. In particular we
!        must have:
!
!                              w >= 0    -->   ray moves from L to T
!
!        Having the ray line equation, we now must see if and where the domain boundaries
!        are crossed. For each domain boundary we have very simple plane equations:
!
!                     domain yz-faces  -->  plane equations: x = xminDomain and x = xmaxDomain
!                     domain xz-faces  -->  plane equations: y = yminDomain and y = ymaxDomain
!                     domain xy-faces  -->  plane equations: z = zminDomain and z = zmaxDomain
!
!        Lets assume we have a plane equation x = a. Then we find the 'w' value, such that Px = a
!        is on the plane. We obtain from the ray line equation:
!
!                                    w = (a - Lx) / (Tx - Lx)
!
!        From this we get the corresponding Py and Pz coordinates:
!
!                                   Py = Ly + w * (Ty - Ly)
!                                   Pz = Lz + w * (Tz - Lz)
!
!        Significance of the 'w' values:
!
!                         i)     w < 0  -->  ray moves away from the domain         (exclude)
!                        ii)     w > 1  -->  target point is outside of the domain  (exclude)
!                       iii)     w = 0  -->  lens area touches domain boundary      (exclude)
!                        iv)     w = 1  -->  target area touches domain boundary    (ok,can happen)
!                         v) 0 < w < 1  -->  proper lens and target positions       (ok)
!
!        If the 'w' value is ok, we have to check, if the point (Py,Pz) is actually contained on the
!        domain yz-face. If yes, add this 'w' to the allowed w-list. To find the relevant 'w' we
!        need to pick the smallest 'w' from the allowed w-list. If the list turns out to be
!        empty, then we know that the ray is moving away from the domain. This should never
!        happen as the target area is supposed to be entirely contained in the domain.
!
!
!
      startGrid      = .true.
      moreGridPoints = .true.
      usedGridPoints = 0

      do while (moreGridPoints)

         call thsc_beam3DGridPoints (targetSemiAxisMajor,                &
                                     targetSemiAxisMinor,                &
                                     seed,                               &
                                     numberOfRays,                       &
                                     startGrid,                          &
                                     BEAM_GRID_ARRAYSIZE,                &
                                                     moreGridPoints,     &
                                                     numberOfGridPoints, &
                                                     xGrid,              &
                                                     yGrid               )
         do n = 1, numberOfGridPoints

            eTx = xGrid (n)                                     ! local x-coordinate in target ellipse
            eTy = yGrid (n)                                     ! local y-coordinate in target ellipse
            eLx = eTx * magnifyT2L                              ! local x-coordinate in lens ellipse
            eLy = eTy * magnifyT2L                              ! local y-coordinate in lens ellipse

            Lx = eLx * u1x  +  eLy * u2x  +  lensX              ! global lens ray x-coordinate
            Ly = eLx * u1y  +  eLy * u2y  +  lensY              ! global lens ray y-coordinate
            Lz = eLx * u1z  +  eLy * u2z  +  lensZ              ! global lens ray z-coordinate
            Tx = eTx * u1x  +  eTy * u2x  +  targetX            ! global target ray x-coordinate
            Ty = eTx * u1y  +  eTy * u2y  +  targetY            ! global target ray y-coordinate
            Tz = eTx * u1z  +  eTy * u2z  +  targetZ            ! global target ray z-coordinate

            Rx = Tx - Lx                                        ! ray vector x-coordinate
            Ry = Ty - Ly                                        ! ray vector y-coordinate
            Rz = Tz - Lz                                        ! ray vector z-coordinate

            parallel2YZplane = (Rx == 0.0)
            parallel2XZplane = (Ry == 0.0)
            parallel2XYplane = (Rz == 0.0)
!
!
!     ...Start the search for the smallest 'w' such that: 0 < w <= 1. The initial condition on
!        the 'w' is such that it corresponds to a nonvalid positive number, which can be checked
!        against after the search is completed.
!
!        Check first, if ray hits any of the two boundary yz-faces of the domain. Note, that
!        while the check is being performed using the computational domain, the rays will be
!        placed exactly on the user defined domain.
!
!
            wNotValid = 2.0
            w = wNotValid

            if (.not. parallel2YZplane) then

                RxInv   = 1.0 / Rx
                wtest   = (userDomainXmin - Lx) * RxInv
                proceed = (wtest > 0.0) .and. (wtest <= 1.0) .and. (wtest <= w)

                if (proceed) then
                    Py = Ly + wtest * Ry
                    Pz = Lz + wtest * Rz
                    onDomainFace =      (Py >= compDomainYmin) .and. (Py <= compDomainYmax) &
                                  .and. (Pz >= compDomainZmin) .and. (Pz <= compDomainZmax)
                    if (onDomainFace) then
                        w = wtest
                        rayX = userDomainXmin
                        rayY = min (  Py, userDomainYmax)          !
                        rayY = max (rayY, userDomainYmin)          ! force rays on user defined domain
                        rayZ = min (  Pz, userDomainZmax)          !
                        rayZ = max (rayZ, userDomainZmin)          !
                    end if
                end if

                wtest   = (userDomainXmax - Lx) * RxInv
                proceed = (wtest > 0.0) .and. (wtest <= 1.0) .and. (wtest <= w)

                if (proceed) then
                    Py = Ly + wtest * Ry
                    Pz = Lz + wtest * Rz
                    onDomainFace =      (Py >= compDomainYmin) .and. (Py <= compDomainYmax) &
                                  .and. (Pz >= compDomainZmin) .and. (Pz <= compDomainZmax)
                    if (onDomainFace) then
                        w = wtest
                        rayX = userDomainXmax
                        rayY = min (  Py, userDomainYmax)
                        rayY = max (rayY, userDomainYmin)
                        rayZ = min (  Pz, userDomainZmax)
                        rayZ = max (rayZ, userDomainZmin)
                    end if
                end if

            end if
!
!
!     ...Next check, if ray hits any of the two boundary xz-faces of the domain.
!
!
            if (.not. parallel2XZplane) then

                RyInv   = 1.0 / Ry
                wtest   = (userDomainYmin - Ly) * RyInv
                proceed = (wtest > 0.0) .and. (wtest <= 1.0) .and. (wtest <= w)

                if (proceed) then
                    Px = Lx + wtest * Rx
                    Pz = Lz + wtest * Rz
                    onDomainFace =      (Px >= compDomainXmin) .and. (Px <= compDomainXmax) &
                                  .and. (Pz >= compDomainZmin) .and. (Pz <= compDomainZmax)
                    if (onDomainFace) then
                        w = wtest
                        rayY = userDomainYmin
                        rayX = min (  Px, userDomainXmax)
                        rayX = max (rayX, userDomainXmin)
                        rayZ = min (  Pz, userDomainZmax)
                        rayZ = max (rayZ, userDomainZmin)
                    end if
                end if

                wtest   = (userDomainYmax - Ly) * RyInv
                proceed = (wtest > 0.0) .and. (wtest <= 1.0) .and. (wtest <= w)

                if (proceed) then
                    Px = Lx + wtest * Rx
                    Pz = Lz + wtest * Rz
                    onDomainFace =      (Px >= compDomainXmin) .and. (Px <= compDomainXmax) &
                                  .and. (Pz >= compDomainZmin) .and. (Pz <= compDomainZmax)
                    if (onDomainFace) then
                        w = wtest
                        rayY = userDomainYmax
                        rayX = min (  Px, userDomainXmax)
                        rayX = max (rayX, userDomainXmin)
                        rayZ = min (  Pz, userDomainZmax)
                        rayZ = max (rayZ, userDomainZmin)
                    end if
                end if

            end if
!
!
!     ...Finally, check, if ray hits any of the two boundary xy-faces of the domain.
!
!
            if (.not. parallel2XYplane) then

                RzInv   = 1.0 / Rz
                wtest   = (userDomainZmin - Lz) * RzInv
                proceed = (wtest > 0.0) .and. (wtest <= 1.0) .and. (wtest <= w)

                if (proceed) then
                    Px = Lx + wtest * Rx
                    Py = Ly + wtest * Ry
                    onDomainFace =      (Px >= compDomainXmin) .and. (Px <= compDomainXmax) &
                                  .and. (Py >= compDomainYmin) .and. (Py <= compDomainYmax)
                    if (onDomainFace) then
                        w = wtest
                        rayZ = userDomainZmin
                        rayX = min (  Px, userDomainXmax)
                        rayX = max (rayX, userDomainXmin)
                        rayY = min (  Py, userDomainYmax)
                        rayY = max (rayY, userDomainYmin)
                    end if
                end if

                wtest   = (userDomainZmax - Lz) * RzInv
                proceed = (wtest > 0.0) .and. (wtest <= 1.0) .and. (wtest <= w)

                if (proceed) then
                    Px = Lx + wtest * Rx
                    Py = Ly + wtest * Ry
                    onDomainFace =      (Px >= compDomainXmin) .and. (Px <= compDomainXmax) &
                                  .and. (Py >= compDomainYmin) .and. (Py <= compDomainYmax)
                    if (onDomainFace) then
                        w = wtest
                        rayZ = userDomainZmax
                        rayX = min (  Px, userDomainXmax)
                        rayX = max (rayX, userDomainXmin)
                        rayY = min (  Py, userDomainYmax)
                        rayY = max (rayY, userDomainYmin)
                    end if
                end if

            end if
!
!
!     ...Catch the situation in which the ray did not make it. This should never happen,
!        because the entire target area is inside the domain. Note, that if it passes this
!        test, then we know for sure (from the code structure above) that the ray's position
!        is on one of the boundaries and hence on a block.
!
!
            rayNotOnBoundary = (w == wNotValid)

            if (rayNotOnBoundary) then
                call Driver_abortFlash("thsc_createLaserRays3DRec: ray does not hit domain boundary!")
            end if
!
!
!     ...loop over all blocks and see, if ray is contained in one of it. As soon as that block
!        is found, exit the block loop, since each ray can be assigned to only one block.
!        A ray belongs to a block, if its x,y,z coordinate is such that:
!
!                        x,y,z block lower limit  <=  ray x,y,z  <  x,y,z block upper limit
!
!        except when any of the upper limits of the block coincide with the domain boundaries.
!        In that case the less '<' sign on the right must be replaced by a <= sign, otherwise
!        rays will dissapear and not accounted for, resulting in beam power loss.
!
!
            do block = 1, blockCount

               xminBlock = blockBndBox (1,block)
               xmaxBlock = blockBndBox (2,block)
               yminBlock = blockBndBox (3,block)
               ymaxBlock = blockBndBox (4,block)
               zminBlock = blockBndBox (5,block)
               zmaxBlock = blockBndBox (6,block)

               xminLimit = (rayX >= xminBlock)
               yminLimit = (rayY >= yminBlock)
               zminLimit = (rayZ >= zminBlock)
               xmaxLimit = (rayX <  xmaxBlock) .or. ((rayX == xmaxBlock) .and. (xmaxBlock == userDomainXmax))
               ymaxLimit = (rayY <  ymaxBlock) .or. ((rayY == ymaxBlock) .and. (ymaxBlock == userDomainYmax))
               zmaxLimit = (rayZ <  zmaxBlock) .or. ((rayZ == zmaxBlock) .and. (zmaxBlock == userDomainZmax))

               inBlock  =      xminLimit &
                         .and. xmaxLimit &
                         .and. yminLimit &
                         .and. ymaxLimit &
                         .and. zminLimit &
                         .and. zmaxLimit

               if (inBlock) then

                   distToFaceMinX = abs (xminBlock - rayX)
                   distToFaceMaxX = abs (xmaxBlock - rayX)
                   distToFaceMinY = abs (yminBlock - rayY)
                   distToFaceMaxY = abs (ymaxBlock - rayY)
                   distToFaceMinZ = abs (zminBlock - rayZ)
                   distToFaceMaxZ = abs (zmaxBlock - rayZ)

                   blockFaceMinX = (distToFaceMinX < cellWallThicknessHalf)
                   blockFaceMaxX = (distToFaceMaxX < cellWallThicknessHalf)
                   blockFaceMinY = (distToFaceMinY < cellWallThicknessHalf)
                   blockFaceMaxY = (distToFaceMaxY < cellWallThicknessHalf)
                   blockFaceMinZ = (distToFaceMinZ < cellWallThicknessHalf)
                   blockFaceMaxZ = (distToFaceMaxZ < cellWallThicknessHalf)

                   blockReflectMinX = (blockBoundary (1,block) == REFLECTING)
                   blockReflectMaxX = (blockBoundary (2,block) == REFLECTING)
                   blockReflectMinY = (blockBoundary (3,block) == REFLECTING)
                   blockReflectMaxY = (blockBoundary (4,block) == REFLECTING)
                   blockReflectMinZ = (blockBoundary (5,block) == REFLECTING)
                   blockReflectMaxZ = (blockBoundary (6,block) == REFLECTING)

                   rayReflects =     (blockFaceMinX .and. blockReflectMinX) &
                                .or. (blockFaceMaxX .and. blockReflectMaxX) &
                                .or. (blockFaceMinY .and. blockReflectMinY) &
                                .or. (blockFaceMaxY .and. blockReflectMaxY) &
                                .or. (blockFaceMinZ .and. blockReflectMinZ) &
                                .or. (blockFaceMaxZ .and. blockReflectMaxZ)

                   if (.not.rayReflects) then

                       thsc_rayCount = thsc_rayCount + 1              ! this count is per processor, not block

                       if (thsc_rayCount > thsc_maxRayCount) then
                           call Driver_abortFlash ("thsc_createLaserRays3DRec: Not enough storage for rays array")
                       end if

                       blockID = blockList (block)

                       RsizeInv = 1.0 / sqrt (Rx * Rx + Ry * Ry + Rz * Rz)

                       uRx = Rx * RsizeInv                        ! unit vector along ray vector
                       uRy = Ry * RsizeInv
                       uRz = Rz * RsizeInv

                       rayWeight = thsc_beamCrossSectionWeight (functionType,                   &
                                                                x        = eTx,                 &
                                                                y        = eTy,                 &
                                                                Cx       = gaussianCenterMajor, &
                                                                Cy       = gaussianCenterMinor, &
                                                                Rx       = gaussianRadiusMajor, &
                                                                Ry       = gaussianRadiusMinor, &
                                                                Exponent = gaussianExponent     )

                       powerFraction = rayWeight * gridWeightInv

                       rayPower = beamPower * powerFraction
                       raySpeed = thsc_speedOfLight

                       velX = uRx * raySpeed
                       velY = uRy * raySpeed
                       velZ = uRz * raySpeed
!
!
!     ...We now need to make sure, that the ray is placed inside the block and not within the block
!        wall. If this is not done, then initial cell index determination can suffer from roundoff
!        errors with placement of the ray in a wrong cell ouside the current block. Note, that even
!        after pushing the ray inside the block is done, there is still the possibility, that the ray
!        sits exactly on a cell face boundary, but this will happen inside the block, so there is no
!        danger of placing the ray initially in the wrong block. The appropriate (initial) nudging for
!        the cell will be done in the corresponding ray tracing routine, as here we do not have the
!        individual cell information.
!
!        Another important point is that we would have to adjust the initial speed of the ray depending
!        on the properties of the initial cell where the ray enters the domain. Since in this routine
!        we don't have individual cell information of each block, we need to postpone this initial speed
!        adjustment to the ray tracing routines. Hence we need a signal for each ray that shows that
!        it has not yet started its ray tracing through the domain. We use the beam ID for that purpose,
!        giving each ray initially a NEGATIVE beam ID number which will change to a POSTIVE beam ID
!        number as soon as it starts travelling through the domain. That way we can impose the speed
!        adjustment right at the beginning of the ray tracing procedure.
!
!
                       if (blockFaceMinX) then
                           rayX = xminBlock + cellWallThicknessHalf
                       else if (blockFaceMaxX) then
                           rayX = xmaxBlock - cellWallThicknessHalf
                       end if

                       if (blockFaceMinY) then
                           rayY = yminBlock + cellWallThicknessHalf
                       else if (blockFaceMaxY) then
                           rayY = ymaxBlock - cellWallThicknessHalf
                       end if

                       if (blockFaceMinZ) then
                           rayZ = zminBlock + cellWallThicknessHalf
                       else if (blockFaceMaxZ) then
                           rayZ = zmaxBlock - cellWallThicknessHalf
                       end if

                       thsc_rays (TRAY_BLCK,thsc_rayCount) = real (blockID)
                       thsc_rays (TRAY_BEAM,thsc_rayCount) = - real (laserBeam)    ! ray has not started tracing
                       thsc_rays (TRAY_PROC,thsc_rayCount) = real (thsc_globalMe)
                       thsc_rays (TRAY_POSX,thsc_rayCount) = rayX
                       thsc_rays (TRAY_POSY,thsc_rayCount) = rayY
                       thsc_rays (TRAY_POSZ,thsc_rayCount) = rayZ
                       thsc_rays (TRAY_VELX,thsc_rayCount) = velX      ! not adjusted to entering domain cell
                       thsc_rays (TRAY_VELY,thsc_rayCount) = velY      ! not adjusted to entering domain cell
                       thsc_rays (TRAY_VELZ,thsc_rayCount) = velZ      ! not adjusted to entering domain cell
                       thsc_rays (TRAY_POWR,thsc_rayCount) = rayPower
                       thsc_rays (TRAY_DENC,thsc_rayCount) = beamCriticalDensity
                       thsc_rays (TRAY_TYPE,thsc_rayCount) = real (TRAY_LASERTYPE)

                       exit

                   end if                                      ! ray reflection condition
               end if                                          ! ray in block
            end do                                             ! block loop
         end do                                                ! individual grid points loop

         usedGridPoints = usedGridPoints + numberOfGridPoints

      end do                                                   ! array of grid points loop

      if (usedGridPoints /= numberOfRays) then
          call Driver_abortFlash ("thsc_createLaserRays3DRec: # of rays / beam grid points mismatch !")
      end if

  end if                                                       ! active beam
!
!
!     ...Deallocate all allocated arrays.
!
!
  deallocate (xGrid)
  deallocate (yGrid)
  deallocate (blockBndBox)
  deallocate (blockBoundary)
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_createLaserRays3DRec
