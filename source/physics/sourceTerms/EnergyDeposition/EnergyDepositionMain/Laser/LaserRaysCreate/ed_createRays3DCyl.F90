!!****if* source/physics/sourceTerms/EnergyDeposition/EnergyDepositionMain/Laser/LaserRaysCreate/ed_createRays3DCyl
!!
!! NAME
!!
!!  ed_createRays3DCyl
!!
!! SYNOPSIS
!!
!!  call ed_createRays3DCyl (integer, intent (in) :: blockCount,
!!                           integer, intent (in) :: blockList (:),
!!                           real,    intent (in) :: timeStep,
!!                           real,    intent (in) :: timeSimulation)
!!
!! DESCRIPTION
!!
!!  Generates 3D cartesian rays and places them in their initial 3D blocks for 3D cylindrical
!!  geometries.
!!
!!  The 3D cylindrical domain is oriented with its z-direction along the global z-axis and
!!  its (r,phi) space along the global (x,y) plane. Global ray positions (x,y,z) and
!!  velocities (vx,vy,vz) get translated to 3D cylindrical positions (r,z,phi) and velocities
!!  (vr,vz,vphi) upon entering the 3D cylindrical domain. Note the order of (r,z,phi)
!!  corresponding to the computational 3D cylindrical axes (IAXIS,JAXIS,ZAXIS).
!!
!!  Since the global z-axis coincides with the 3D cylindrical domain z-axis, the radial position
!!  is defined as x^2 + y^2 from the 3D cylindrical domain center and the angular position is
!!  defined as the counterclockwise rotation angle (in radians) around the z-axis from the
!!  global x-axis.
!!
!!  On exit, all rays hitting the 3D cylindrical domain boundary have been generated for the
!!  current processor. Their 3D cylindrical block ID's are not ordered as the outer loop is over
!!  all beams.
!!
!! ARGUMENTS
!!
!!  blockCount     : Number of blocks on current processor
!!  blockList      : All block ID numbers
!!  timeStep       : current timestep value
!!  timeSimulation : current simulation time
!!
!! NOTES
!!
!!  Contains real function phiRad (x,y,r,delta), which calculates phi angle values in radians
!!  in the range [0,2pi] from an input x,y-coordinate pair and its corresponding radius r =x*x+y*y.
!!  In case r = 0, the tiny delta is used as radius to avoid NaN's.
!!
!!***

subroutine ed_createRays3DCyl (blockCount, blockList, timeStep, timeSimulation)

  use Driver_interface,             ONLY : Driver_abortFlash
 
  use Grid_interface,               ONLY : Grid_getBlkBC,       &
                                           Grid_getBlkBoundBox, &
                                           Grid_getDomainBC

  use Roots_interface,              ONLY : Roots_x2Polynomial
 
  use ed_interface,                 ONLY : ed_beam3DGridPointsDelta,       &
                                           ed_beam3DGridPointsRadial,      &
                                           ed_beam3DGridPointsRecBeam,     &
                                           ed_beam3DGridPointsSquare,      &
                                           ed_beam3DGridPointsStatistical, &
                                           ed_beam3DGridSetupStatistical,  &
                                           ed_beam3DGridWeightStatistical, &
                                           ed_computeBeamPower

  use ed_beamCrossSectionFunctions, ONLY : ed_beamCrossSectionWeight
  
  use EnergyDeposition_data,        ONLY : ed_adjustBySymmetryY,  &
                                           ed_beams,              &
                                           ed_cellWallThicknessX, &  ! 3D cyl radial
                                           ed_cellWallThicknessY, &  ! 3D cyl axial
                                           ed_cellWallThicknessZ, &  ! 3D cyl angular
                                           ed_createRaysExpandY,  &  ! 3D cyl axial
                                           ed_domainErrorMarginX, &  ! 3D cyl   r
                                           ed_domainErrorMarginY, &  ! 3D cyl   z
                                           ed_domainErrorMarginZ, &  ! 3D cyl phi
                                           ed_electronCharge,     &
                                           ed_electronMass,       &
                                           ed_energyInTimestep,   &
                                           ed_globalMe,           &
                                           ed_maxRayCount,        &
                                           ed_numberOfBeams,      &
                                           ed_rayCount,           &
                                           ed_rays,               &
                                           ed_rayZeroPower,       &
                                           ed_speedOfLight,       &
                                           ed_xmaxDomain,         &  ! 3D cyl   r(max)
                                           ed_yminDomain,         &  ! 3D cyl   z(min)
                                           ed_ymaxDomain,         &  ! 3D cyl   z(max)
                                           ed_zminDomain,         &  ! 3D cyl phi(min)
                                           ed_zmaxDomain             ! 3D cyl phi(max)
  
  implicit none

#include "EnergyDeposition.h"
#include "constants.h"

  integer, intent (in) :: blockCount
  integer, intent (in) :: blockList (1:blockCount)
  real,    intent (in) :: timeStep
  real,    intent (in) :: timeSimulation

  character (len = BEAM_STRING_LENGTH) :: functionType
  character (len = BEAM_STRING_LENGTH) :: gridType

  logical :: adjustRaySpeed
  logical :: beamActive
  logical :: blockFaceMinR, blockFaceMaxR
  logical :: blockFaceMinP, blockFaceMaxP
  logical :: blockFaceMinZ, blockFaceMaxZ
  logical :: blockNoEntryMaxR
  logical :: blockNoEntryMinZ, blockNoEntryMaxZ
  logical :: ignoreBoundary
  logical :: inBlock
  logical :: moreGridPoints
  logical :: onDomainFace
  logical :: parallel2XYplane
  logical :: parallel2Zaxis
  logical :: proceed
  logical :: radial3Dcontraction
  logical :: rayAtCircularCenter
  logical :: rayNotOnBoundary, rayNoEntry
  logical :: rmaxLimit, pmaxLimit, zmaxLimit
  logical :: rminLimit, pminLimit, zminLimit
  logical :: seedIncrement, seedInitialize
  logical :: startGrid

  integer :: beam, beamID
  integer :: block, blockID
  integer :: maxGridPoints
  integer :: n
  integer :: nGridPoints
  integer :: nRaysBeam
  integer :: nReal
  integer :: nTics1stDim, nTics2ndDim
  integer :: pulseNumber
  integer :: seed, seedMaximum, seedStepping
  integer :: usedGridPoints

  integer, parameter :: Re = 1
  integer, parameter :: Im = 2

  real    :: beamAspectRatio
  real    :: beamCriticalDensity
  real    :: beamPower
  real    :: cellWallThicknessR, cellWallThicknessP, cellWallThicknessZ
  real    :: cellWallThicknessRhalf, cellWallThicknessPhalf, cellWallThicknessZhalf
  real    :: compDomainRmax
  real    :: compDomainZmin, compDomainZmax
  real    :: criticalDensityFactor
  real    :: delta1stDim, delta2ndDim
  real    :: distToFaceMinR, distToFaceMinP, distToFaceMinZ
  real    :: distToFaceMaxR, distToFaceMaxP, distToFaceMaxZ
  real    :: eTx, eTy, eLx, eLy
  real    :: firstTic1stDim, firstTic2ndDim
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
  real    :: q0, q1, q2
  real    :: r, radius, radiusSquare, radiusSquareCompDomain, radiusSquareUserDomain
  real    :: radial3DcenterX, radial3DcenterY, radial3DtiltingFactor
  real    :: rayPower, raySpeed, rayWeight
  real    :: rayR, rayP, rayZ
  real    :: rmaxBlock, pmaxBlock, zmaxBlock
  real    :: rminBlock, pminBlock, zminBlock
  real    :: RsizeInv
  real    :: Rx, Ry, Rz, RzInv
  real    :: sinphi, cosphi
  real    :: targetSemiAxisMajor, targetSemiAxisMinor
  real    :: targetX, targetY, targetZ
  real    :: Tx, Ty, Tz
  real    :: u1x, u1y, u1z
  real    :: u2x, u2y, u2z
  real    :: uRx, uRy, uRz
  real    :: userDomainRmax
  real    :: userDomainPmin, userDomainPmax
  real    :: userDomainZmin, userDomainZmax
  real    :: velR, velP, velZ
  real    :: w, wtest, wNotValid
  real    :: x, y

  integer :: faces  (LOW:HIGH,1:MDIM)
  integer :: onBoundary (LOW:HIGH,1:MDIM)
  real    :: bndBox (LOW:HIGH,1:MDIM)
  real    :: root   (1:2,1:2)

  real,    allocatable :: xGrid         (:)
  real,    allocatable :: yGrid         (:)
  logical, allocatable :: blockBoundaryNoEntry (:,:)
  real,    allocatable :: blockBndBox   (:,:)

  logical :: domainReflectMinY, domainReflectMaxY
  logical :: domainTranslateY
  integer :: domainBC(LOW:HIGH,1:MDIM)
  real    :: domainPeriodicYr, wP
  real    :: symmetryMultiplier
!
!
!     ...Allocate arrays for holding the beam grid points.
!
!
  maxGridPoints = BEAM_GRID_ARRAYSIZE

  allocate (xGrid (1:maxGridPoints))
  allocate (yGrid (1:maxGridPoints))
!
!
!     ...In order to avoid repeated calls to the grid get bounding box and boundary
!        condition function inside the innermost loop for each ray, we determine the
!        bounding box and boundary conditions for each block beforehand and store
!        this info away for future reference.
!
!
  allocate (blockBndBox   (1:6,1:blockCount))
  allocate (blockBoundaryNoEntry (1:6,1:blockCount))

  do block = 1, blockCount

     blockID = blockList (block)

     call Grid_getBlkBC       (blockID, faces)
     call Grid_getBlkBoundBox (blockID, bndBox)

     blockBndBox   (1,block) = bndBox (LOW ,IAXIS)  ! 3D cyl   r(min)
     blockBndBox   (2,block) = bndBox (HIGH,IAXIS)  ! 3D cyl   r(max)
     blockBndBox   (3,block) = bndBox (LOW ,JAXIS)  ! 3D cyl   z(min)
     blockBndBox   (4,block) = bndBox (HIGH,JAXIS)  ! 3D cyl   z(max)
     blockBndBox   (5,block) = bndBox (LOW ,KAXIS)  ! 3D cyl phi(min)
     blockBndBox   (6,block) = bndBox (HIGH,KAXIS)  ! 3D cyl phi(max)

     blockBoundaryNoEntry (1,block) = (faces(LOW ,IAXIS) == REFLECTING .or. &
                                  onBoundary(LOW, IAXIS) == PERIODIC)
     blockBoundaryNoEntry (2,block) = (faces(HIGH,IAXIS) == REFLECTING .or. &
                                  onBoundary(HIGH,IAXIS) == PERIODIC)
     blockBoundaryNoEntry (3,block) = (faces(LOW ,JAXIS) == REFLECTING .or. &
                                  onBoundary(LOW, JAXIS) == PERIODIC)
     blockBoundaryNoEntry (4,block) = (faces(HIGH,JAXIS) == REFLECTING .or. &
                                  onBoundary(HIGH,JAXIS) == PERIODIC)
     blockBoundaryNoEntry (5,block) = (faces(LOW ,KAXIS) == REFLECTING .or. &
                                  onBoundary(LOW, KAXIS) == PERIODIC)
     blockBoundaryNoEntry (6,block) = (faces(HIGH,KAXIS) == REFLECTING .or. &
                                  onBoundary(HIGH,KAXIS) == PERIODIC)

  end do
!
!
!     ...In case of periodic boundaries for ymin and ymax, we expand the computational domain 
!        to (-inf, inf). Any ray that hits on the expanded portion must be translated to the 
!        original computational domain. This is done by the following transformations, if
!        rayZ < ymin or rayZ > ymax:
!
!                wP = (rayZ - ymin) / (ymax - ymin)
!                wP = wP - floor(wP)
!                rayZ = (1.0 - wP) * ymin + wP * ymax

!     ...In case of reflecting boundaries at ymin or ymax, we expand the computational domain 
!        against the reflection. Any ray that hits on the expanded portion must be mirrored 
!        to the computational domain. This is done by making the following transformations, if 
!        rayZ < ymin:
!
!                rayZ -> 2.0 * ymin - rayZ
!                velZ -> - velZ   (done by inverting the ray vector component Rz -> - Rz)
!
!        if rayZ > ymax:
!
!                rayZ -> 2.0 * ymax - rayZ
!                velZ -> - velZ   (done by inverting the ray vector component Rz -> - Rz)
!
!     ...In case of reflecting boundaries on both ymin and ymax, we expand the computational
!        domain to (-inf, inf). The period of the expanded domain is twice the size of the 
!        original computational domain. Any ray that hits on the expanded portion must be mapped 
!        to the original computational domain. This is done by the following transformations,
!        if rayZ < ymin or rayZ > ymax:
!
!                wP = (rayZ - ymin) / (yR - ymin)
!                wP = wP - floor(wP)
!                rayZ = (1.0 - wP) * ymin + wP * yR
!
!        which maps rayY to [ymin, yR = 2.0 * ymax - ymin) then do the same thing as in the
!        case of reflecting ymax boundary.
!
!
  call Grid_getDomainBC(domainBC)
  symmetryMultiplier = 1.0

  userDomainRmax = ed_xmaxDomain

  domainReflectMinY = .false.
  domainReflectMaxY = .false.
  domainTranslateY = .false.
  userDomainZmin = ed_yminDomain
  userDomainZmax = ed_ymaxDomain
  if (ed_createRaysExpandY) then
     domainReflectMinY = (domainBC(LOW,JAXIS) == REFLECTING)
     domainReflectMaxY = (domainBC(HIGH,JAXIS) == REFLECTING)
     domainTranslateY = (domainBC(LOW,JAXIS) == PERIODIC .or. &
                        (domainReflectMinY .and. domainReflectMaxY))
     if (domainTranslateY) then
        userDomainZmin = -HUGE(1.0)
        userDomainZmax =  HUGE(1.0)
        if (domainReflectMaxY) then
           domainPeriodicYr = 2.0 * ed_ymaxDomain - ed_yminDomain
        else
           domainPeriodicYr = ed_ymaxDomain
        end if
     else if (domainReflectMinY) then
        userDomainZmin = 2.0 * ed_yminDomain - ed_ymaxDomain
        if (ed_adjustBySymmetryY) symmetryMultiplier = 0.5
     else if (domainReflectMaxY) then
        userDomainZmax = 2.0 * ed_ymaxDomain - ed_yminDomain
        if (ed_adjustBySymmetryY) symmetryMultiplier = 0.5
     end if
  end if

  userDomainPmin = ed_zminDomain
  userDomainPmax = ed_zmaxDomain
!
!
!     ...Set the computational domain boundaries. These will be used to decide, whether
!        rays hit the domain boundaries. The computational domain is slightly larger
!        in each dimensional direction to allow for computational rounding errors. Usage
!        of the user defined domain only results in potential loss of rays due to boundary
!        misses.
!
!
  compDomainRmax = userDomainRmax + ed_domainErrorMarginX
  compDomainZmin = userDomainZmin - ed_domainErrorMarginY
  compDomainZmax = userDomainZmax + ed_domainErrorMarginY
!
!
!     ...Evaluate some needed data.
!
!
  radiusSquareCompDomain = compDomainRmax * compDomainRmax
  radiusSquareUserDomain = userDomainRmax * userDomainRmax
  criticalDensityFactor  = ed_electronMass * PI / (ed_electronCharge * ed_electronCharge)
  cellWallThicknessR     = ed_cellWallThicknessX           !
  cellWallThicknessP     = ed_cellWallThicknessZ           ! to make the code more readable
  cellWallThicknessZ     = ed_cellWallThicknessY           !
  cellWallThicknessRhalf = 0.5 * cellWallThicknessR
  cellWallThicknessPhalf = 0.5 * cellWallThicknessP
  cellWallThicknessZhalf = 0.5 * cellWallThicknessZ
!
!
!     ...Outer loop over all (still active) beams. A beam is considered active, if its
!        power is such that it will produce on average rays that are considered to have
!        power above the ray zero power threshold.
!
!
  do beam = 1, ed_numberOfBeams

     nRaysBeam   = ed_beams (beam) % numberOfRays
     nRaysBeam   = nint (nRaysBeam * symmetryMultiplier)
     pulseNumber = ed_beams (beam) % pulseNumber

     call ed_computeBeamPower (timeStep, timeSimulation, pulseNumber,   beamPower)

     beamActive = (beamPower > real (nRaysBeam) * ed_rayZeroPower)

     if (beamActive) then

         adjustRaySpeed        = ed_beams (beam) % adjustInitialRaySpeed
         delta1stDim           = ed_beams (beam) % gridDelta1stDim
         delta2ndDim           = ed_beams (beam) % gridDelta2ndDim
         firstTic1stDim        = ed_beams (beam) % gridFirstTic1stDim
         firstTic2ndDim        = ed_beams (beam) % gridFirstTic2ndDim
         frequency             = ed_beams (beam) % frequency
         functionType          = ed_beams (beam) % crossSectionFunctionType
         gaussianCenterMajor   = ed_beams (beam) % gaussianCenterMajor
         gaussianCenterMinor   = ed_beams (beam) % gaussianCenterMinor
         gaussianExponent      = ed_beams (beam) % gaussianExponent
         gaussianRadiusMajor   = ed_beams (beam) % gaussianRadiusMajor
         gaussianRadiusMinor   = ed_beams (beam) % gaussianRadiusMinor
         gridType              = ed_beams (beam) % gridType
         ignoreBoundary        = ed_beams (beam) % ignoreBoundaryCondition
         lensX                 = ed_beams (beam) % lensX
         lensY                 = ed_beams (beam) % lensY
         lensZ                 = ed_beams (beam) % lensZ
         magnifyT2L            = ed_beams (beam) % target2LensMagnification
         nTics1stDim           = ed_beams (beam) % gridnTics1stDim
         nTics2ndDim           = ed_beams (beam) % gridnTics2ndDim
         seed                  = ed_beams (beam) % gridSeed
         seedMaximum           = ed_beams (beam) % gridSeedMaximum
         seedStepping          = ed_beams (beam) % gridSeedStepping
         radial3DcenterX       = ed_beams (beam) % radial3DcenterX
         radial3DcenterY       = ed_beams (beam) % radial3DcenterY
         radial3Dcontraction   = ed_beams (beam) % radial3Dcontraction
         radial3DtiltingFactor = ed_beams (beam) % radial3DtiltingFactor
         targetSemiAxisMajor   = ed_beams (beam) % targetSemiAxisMajor
         targetSemiAxisMinor   = ed_beams (beam) % targetSemiAxisMinor
         targetX               = ed_beams (beam) % targetX
         targetY               = ed_beams (beam) % targetY
         targetZ               = ed_beams (beam) % targetZ
         u1x                   = ed_beams (beam) % semiAxisUnitMajorX
         u1y                   = ed_beams (beam) % semiAxisUnitMajorY
         u1z                   = ed_beams (beam) % semiAxisUnitMajorZ
         u2x                   = ed_beams (beam) % semiAxisUnitMinorX
         u2y                   = ed_beams (beam) % semiAxisUnitMinorY
         u2z                   = ed_beams (beam) % semiAxisUnitMinorZ

         beamAspectRatio     = targetSemiAxisMajor / targetSemiAxisMinor
         beamCriticalDensity = criticalDensityFactor * frequency * frequency
!
!
!     ...If initial ray speed adjustment is wanted, we would have to adjust the initial speed of the
!        ray depending on the properties of the initial cell where the ray enters the domain. Since in
!        this routine we don't have individual cell information of each block, we need to postpone
!        this initial speed adjustment to the ray tracing routines. Hence we need a signal for each
!        ray that shows that it has not yet started its ray tracing through the domain. We use the
!        beam ID for that purpose, giving each ray initially a NEGATIVE beam ID number which will
!        change to a POSTIVE beam ID number as soon as it starts travelling through the domain. That
!        way we can impose the speed adjustment right at the beginning of the ray tracing procedure.
!        If no initial ray speed adjustment is wanted, the beam ID is set POSITIVE from the start.
!
!
         if (adjustRaySpeed) then
             beamID = - beam
         else
             beamID = beam
         end if
!
!
!     ...Get the proper grid weight. In case of statistical grids, the grid weight has
!        to be recalculated every time step. For regular grids, we use the value evaluated
!        during setup of the beams. The statistical grids need a setup call every time step,
!        in order to set a different seed value for the random number generator. This
!        new seed value needs to be stored into the beams array.
!
!
         if (gridType == 'statistical2D') then

             seedInitialize = .false.
             seedIncrement  = .true.

             call ed_beam3DGridSetupStatistical  (seedInitialize,                 &
                                                  seedIncrement,                  &
                                                  beam,                           &
                                                  seedMaximum,                    &
                                                  seedStepping,                   &
                                                                             seed )

             call ed_beam3DGridWeightStatistical (beam,                           &
                                                  targetSemiAxisMajor,            &
                                                  targetSemiAxisMinor,            &
                                                  functionType,                   &
                                                  gaussianExponent,               &
                                                  gaussianRadiusMajor,            &
                                                  gaussianRadiusMinor,            &
                                                  gaussianCenterMajor,            &
                                                  gaussianCenterMinor,            &
                                                  seed,                           &
                                                  nRaysBeam,                      &
                                                                       gridWeight )

             ed_beams (beam) % gridSeed   = seed
             ed_beams (beam) % gridWeight = gridWeight
         else
             gridWeight = ed_beams (beam) % gridWeight
         end if

         gridWeightInv = 1.0 / gridWeight
!
!
!     ...Create all rays for the current beam. This is done by looping over all possible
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
!        Having the ray line equation, we now must see if and where the 3D cylindrical domain
!        boundaries are crossed. For each domain boundary we have the following equations:
!
!                     domain  r-face   -->  curved equation: x^2 + y^2 = rmaxDomain^2
!                     domain xy-faces  -->  plane equations: z = zminDomain and z = zmaxDomain
!
!        We have thus two kind of surface equations to deal with:
!
!        1) Plane equation z = a. We find the 'w' value, such that Pz = a is on the plane.
!           We obtain from the ray line equation:
!
!                                    w = (a - Lz) / (Tz - Lz)
!
!        2) Curved equation x^2 + y^2 = a. We find the 'w' value, such that Px^2 + Py^2 = a
!           is on the circle. From the ray line equation we get the following quadratic equation
!           in w:
!
!                  [Rx^2 + Ry^2] w^2 + 2[Lx*Rx + Ly*Ry] w + [Lx^2 + Ly^2 - a] = 0
!
!           with two possible solutions. Note the extra possibility of complex 'w', indicating
!           a miss of the domain.
!
!        Significance of the possible 'w' values:
!
!                     i)     w < 0        -->  ray moves away from the domain         (exclude)
!                    ii)     w > 1        -->  target point is outside of the domain  (exclude)
!                   iii)     w = 0        -->  lens area touches domain boundary      (exclude)
!                    iv)     w = complex  -->  ray misses circular domain boundary    (exclude)
!                     v)     w = 1        -->  target area touches domain boundary    (ok,can happen)
!                    vi) 0 < w < 1        -->  proper lens and target positions       (ok)
!
!        If the 'w' value is ok, we have to check, if the point (Px,Py,Pz) is actually contained
!        on the domain surface. Again we have here the two cases:
!
!        1) Planar case: We check if the point (Px,Py) is contained in the domain xy-face. The
!           domain xy-face is circular with radius equal to 'xmaxDomain'.
!
!        2) Curved case: We check, if the point (Pz) is contained in the z-range defining the
!           curved domain (i.e. the cylinder height).
!
!        If the 'w' pass these checks, we add this 'w' to the allowed w-list. To find the
!        relevant 'w' we need to pick the smallest 'w' from the allowed w-list. If the list turns
!        out to be empty, then we know that the ray is moving away from or not touching the domain.
!        This should never happen as the target area is supposed to be entirely contained in the domain.
!
!
!
         startGrid      = .true.
         moreGridPoints = .true.
         usedGridPoints = 0

         do while (moreGridPoints)

            if (gridType == 'delta2D') then

                call ed_beam3DGridPointsDelta       (targetSemiAxisMajor,            &
                                                     targetSemiAxisMinor,            &
                                                     nTics1stDim,                    &
                                                     nTics2ndDim,                    &
                                                     delta1stDim,                    &
                                                     delta2ndDim,                    &
                                                     firstTic1stDim,                 &
                                                     firstTic2ndDim,                 &
                                                     startGrid,                      &
                                                     maxGridPoints,                  &
                                                                     moreGridPoints, &
                                                                     nGridPoints,    &
                                                                     xGrid,          &
                                                                     yGrid           )
            else if (gridType == 'square2D') then

                call ed_beam3DGridPointsSquare      (targetSemiAxisMajor,            &
                                                     targetSemiAxisMinor,            &
                                                     nTics1stDim,                    &
                                                     nTics2ndDim,                    &
                                                     delta1stDim,                    &
                                                     startGrid,                      &
                                                     maxGridPoints,                  &
                                                                     moreGridPoints, &
                                                                     nGridPoints,    &
                                                                     xGrid,          &
                                                                     yGrid           )
            else if (gridType == 'radial2D') then

                call ed_beam3DGridPointsRadial      (targetSemiAxisMajor,            &
                                                     targetSemiAxisMinor,            &
                                                     nTics1stDim,                    &
                                                     nTics2ndDim,                    &
                                                     delta1stDim,                    &
                                                     delta2ndDim,                    &
                                                     firstTic1stDim,                 &
                                                     firstTic2ndDim,                 &
                                                     startGrid,                      &
                                                     maxGridPoints,                  &
                                                                     moreGridPoints, &
                                                                     nGridPoints,    &
                                                                     xGrid,          &
                                                                     yGrid           )
            else if (gridType == 'rectangular2D') then

                call ed_beam3DGridPointsRecBeam     (nTics1stDim,                    &
                                                     nTics2ndDim,                    &
                                                     delta1stDim,                    &
                                                     delta2ndDim,                    &
                                                     startGrid,                      &
                                                     maxGridPoints,                  &
                                                                     moreGridPoints, &
                                                                     nGridPoints,    &
                                                                     xGrid,          &
                                                                     yGrid           )
            else if (gridType == 'statistical2D') then

                call ed_beam3DGridPointsStatistical (beam,                           &
                                                     targetSemiAxisMajor,            &
                                                     targetSemiAxisMinor,            &
                                                     seed,                           &
                                                     nRaysBeam,                      &
                                                     startGrid,                      &
                                                     maxGridPoints,                  &
                                                                     moreGridPoints, &
                                                                     nGridPoints,    &
                                                                     xGrid,          &
                                                                     yGrid           )
            else
                call Driver_abortFlash ('[ed_createRays3DCyl] ERROR: unknown 3D beam grid type')
            end if

            do n = 1, nGridPoints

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

               parallel2Zaxis   = (Rx == 0.0) .and. (Ry == 0.0)
               parallel2XYplane = (Rz == 0.0)
!
!
!     ...Start the search for the smallest 'w' such that: 0 < w <= 1. The initial condition on
!        the 'w' is such that it corresponds to a nonvalid positive number, which can be checked
!        against after the search is completed.
!
!        Check first, if ray hits any of the two circular boundary global xy-faces (r,phi of the domain).
!        The 3D cylindrical z-axis is the FLASH y-axis. Note, that while the check is being performed
!        using the computational domain, the rays will be placed exactly on the user defined domain.
!        Make also sure that the r-coordinate of the ray is never zero.
!
!
               wNotValid = 2.0
               w = wNotValid

               if (.not. parallel2XYplane) then

                   RzInv   = 1.0 / Rz
                   wtest   = (userDomainZmin - Lz) * RzInv
                   proceed = (wtest > 0.0) .and. (wtest <= 1.0) .and. (wtest <= w)

                   if (proceed) then
                       Px = Lx + wtest * Rx
                       Py = Ly + wtest * Ry
                       radiusSquare = Px * Px + Py * Py
                       onDomainFace = radiusSquare <= radiusSquareCompDomain

                       if (onDomainFace) then
                           w = wtest
                           r = sqrt (radiusSquare)
                           rayR = min (r,    userDomainRmax)
                           rayR = max (rayR, cellWallThicknessRhalf)
                           rayP = phiRad (Px, Py, r, cellWallThicknessRhalf)
                           rayP = min (rayP, userDomainPmax)
                           rayP = max (rayP, userDomainPmin)
                           rayZ = userDomainZmin
                       end if
                   end if

                   wtest   = (userDomainZmax - Lz) * RzInv
                   proceed = (wtest > 0.0) .and. (wtest <= 1.0) .and. (wtest <= w)

                   if (proceed) then
                       Px = Lx + wtest * Rx
                       Py = Ly + wtest * Ry
                       radiusSquare = Px * Px + Py * Py
                       onDomainFace = radiusSquare <= radiusSquareCompDomain

                       if (onDomainFace) then
                           w = wtest
                           r = sqrt (radiusSquare)
                           rayR = min (r,    userDomainRmax)
                           rayR = max (rayR, cellWallThicknessRhalf)
                           rayP = phiRad (Px, Py, r, cellWallThicknessRhalf)
                           rayP = min (rayP, userDomainPmax)
                           rayP = max (rayP, userDomainPmin)
                           rayZ   = userDomainZmax
                       end if
                   end if

               end if
!
!
!     ...Next check, if ray hits the curved part of the 2D cylindrical circular domain.
!
!
               if (.not. parallel2Zaxis) then

                   q2 = Rx * Rx + Ry * Ry
                   q1 = Lx * Rx + Ly * Ry
                   q0 = Lx * Lx + Ly * Ly - radiusSquareUserDomain
                   q1 = (q1 + q1) / q2
                   q0 = q0 / q2

                   call Roots_x2Polynomial (q1,q0,  nReal,root)

                   if (nReal > 0) then

                       wtest   = root (1,Re)
                       proceed = (wtest > 0.0) .and. (wtest <= 1.0) .and. (wtest <= w)

                       if (proceed) then
                           Pz = Lz + wtest * Rz
                           onDomainFace = (Pz >= compDomainZmin) .and. (Pz <= compDomainZmax)

                           if (onDomainFace) then
                               w = wtest
                               Px = Lx + wtest * Rx
                               Py = Ly + wtest * Ry
                               rayR = userDomainRmax
                               rayP = phiRad (Px, Py, userDomainRmax, cellWallThicknessRhalf)
                               rayP = min (rayP, userDomainPmax)
                               rayP = max (rayP, userDomainPmin)
                               rayZ = min (  Pz, userDomainZmax)
                               rayZ = max (rayZ, userDomainZmin)
                           end if
                       end if

                       wtest   = root (2,Re)
                       proceed = (wtest > 0.0) .and. (wtest <= 1.0) .and. (wtest <= w)

                       if (proceed) then
                           Pz = Lz + wtest * Rz
                           onDomainFace = (Pz >= compDomainZmin) .and. (Pz <= compDomainZmax)

                           if (onDomainFace) then
                               w = wtest
                               Px = Lx + wtest * Rx
                               Py = Ly + wtest * Ry
                               rayR = userDomainRmax
                               rayP = phiRad (Px, Py, userDomainRmax, cellWallThicknessRhalf)
                               rayP = min (rayP, userDomainPmax)
                               rayP = max (rayP, userDomainPmin)
                               rayZ = min (  Pz, userDomainZmax)
                               rayZ = max (rayZ, userDomainZmin)
                           end if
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
                   call Driver_abortFlash("ed_createRays3DCyl: ray misses domain boundary!")
               end if
!
!
!     ...In case of reflecting or periodic boundaries, handle the rays in the expanded portion. 
!        They must be placed on the computational domain with the ray vector mapped by translation
!        and/or reflection
!
!
               if (domainTranslateY) then
                   wP = (rayZ - ed_yminDomain) / (domainPeriodicYr - ed_yminDomain)
                   wP = wP - floor(wP)
                   rayZ = (1.0 - wP) * ed_yminDomain + wP * domainPeriodicYr
               end if
               if (domainReflectMinY .and. rayZ < ed_yminDomain) then
                   Rz   = -Rz
                   rayZ = 2.0 * ed_yminDomain - rayZ
                   rayZ = min(rayZ, ed_ymaxDomain)          !
               end if
               if (domainReflectMaxY .and. rayZ > ed_ymaxDomain) then
                   Rz   = -Rz
                   rayZ = 2.0 * ed_ymaxDomain - rayZ
                   rayZ = max(rayZ, ed_yminDomain)          !
               end if
!     ...loop over all 3D cylindrical blocks and see, if ray is contained in one of it. As soon as
!        that block is found, exit the block loop, since each ray can be assigned to only one block.
!        A 3D ray belongs to a 3D cylindrical block, if its (r,phi,z) coordinate is such that:
!
!            (r,phi,z) block lower limit  <=  ray (r,phi,z)  <  (r,phi,z) block upper limit
!
!        except when any of the upper limits of the block coincide with the domain boundaries.
!        In that case the less '<' sign on the right must be replaced by a <= sign, otherwise
!        rays will dissapear and not accounted for, resulting in beam power loss.
!
!        Also note, that the r block lower limit face as well as the angular block faces are never
!        part of the 3D cylindrical domain surface. Hence the reflecting condition must be ignored
!        on these faces, otherwise rays hitting exactly by chance these faces will be eliminated.
!        The faces that matter in these cases are the z block lower and upper limit block faces.
!
!        Also (re)calculate the 3D cylindrical domain (x,y) global coordinate ray crossing point
!        in 3D cartesian coordinates. This info will be needed to determine the right initial
!        (r,phi) velocities. The 3D cylindrical unit vectors are fixed for the z-axis and rotating
!        for the (r,phi) axes. At a certain point (Px,Py,Pz), the 3D cylindrical unit vectors are
!        in terms of the global (x,y,z) axes:
!
!                             ur = (  cos phi, sin phi, 0)
!                             up = (- sin phi, cos phi, 0)
!                             uz = (        0,       0, 1)
!
!        where phi is the 3D cylindrical angle at that point. Hence we have:
!
!                             cos phi = Px / sqrt (Px*Px + Py*Py)
!                             sin phi = Py / sqrt (Px*Px + Py*Py)
!
!        The 3D cylindrical velocity components of a ray vector (Rx,Ry,Rz) with unit vector uR
!        are given by:
!
!                             vr = v0 * (uR dot ur)
!                             vp = v0 * (uR dot up)  ! this is in cm/s (not in rad/s)
!                             vz = v0 * (uR dot uz)
!
!        with v0 being the initial ray speed. Hence we have that:
!
!                             vr = v0 * (uRx * cos phi + uRy * sin phi)
!                             vp = v0 * (uRy * cos phi - uRx * sin phi)
!                             vz = v0 * uRz
!
!        Note that special care needs to be taken, when the ray hits the domain at the 3D
!        cylindrical center (Px*Px + Py*Py = 0) with no 3D cylindrical radius. In this case
!        we nudge the ray slightly along the +ve global x-axis (i.e., we set cos phi = 1 and
!        sin phi = 0).
!
!
               do block = 1, blockCount

                  rminBlock = blockBndBox (1,block)  ! 3D cyl   r min
                  rmaxBlock = blockBndBox (2,block)  ! 3D cyl   r max
                  zminBlock = blockBndBox (3,block)  ! 3D cyl   z min
                  zmaxBlock = blockBndBox (4,block)  ! 3D cyl   z max
                  pminBlock = blockBndBox (5,block)  ! 3D cyl phi min
                  pmaxBlock = blockBndBox (6,block)  ! 3D cyl phi max

                  rminLimit = (rayR >= rminBlock)
                  zminLimit = (rayZ >= zminBlock)
                  pminLimit = (rayP >= pminBlock)
                  rmaxLimit = (rayR <  rmaxBlock) .or. ((rayR == rmaxBlock) .and. (rmaxBlock == userDomainRmax))
                  zmaxLimit = (rayZ <  zmaxBlock) .or. ((rayZ == zmaxBlock) .and. (zmaxBlock == userDomainZmax))
                  pmaxLimit = (rayP <  pmaxBlock) .or. ((rayP == pmaxBlock) .and. (pmaxBlock == userDomainPmax))

                  inBlock  =      rminLimit &
                            .and. rmaxLimit &
                            .and. zminLimit &
                            .and. zmaxLimit &
                            .and. pminLimit &
                            .and. pmaxLimit

                  if (inBlock) then

                      distToFaceMinR = abs (rminBlock - rayR)
                      distToFaceMaxR = abs (rmaxBlock - rayR)
                      distToFaceMinZ = abs (zminBlock - rayZ)
                      distToFaceMaxZ = abs (zmaxBlock - rayZ)
                      distToFaceMinP = abs (pminBlock - rayP)
                      distToFaceMaxP = abs (pmaxBlock - rayP)

                      blockFaceMinR = (distToFaceMinR < cellWallThicknessRhalf)
                      blockFaceMaxR = (distToFaceMaxR < cellWallThicknessRhalf)
                      blockFaceMinZ = (distToFaceMinZ < cellWallThicknessZhalf)
                      blockFaceMaxZ = (distToFaceMaxZ < cellWallThicknessZhalf)
                      blockFaceMinP = (distToFaceMinP < cellWallThicknessPhalf)
                      blockFaceMaxP = (distToFaceMaxP < cellWallThicknessPhalf)

                      blockNoEntryMaxR = blockBoundaryNoEntry (2,block)
                      blockNoEntryMinZ = blockBoundaryNoEntry (3,block)
                      blockNoEntryMaxZ = blockBoundaryNoEntry (4,block)

                      rayNoEntry =      (blockFaceMaxR .and. blockNoEntryMaxR) &   ! on the mantle
                                   .or. (blockFaceMinZ .and. blockNoEntryMinZ) &   ! on the lower disk
                                   .or. (blockFaceMaxZ .and. blockNoEntryMaxZ)     ! on the upper disk

                      if (ignoreBoundary .or. .not.rayNoEntry) then

                          ed_rayCount = ed_rayCount + 1              ! this count is per processor, not block

                          if (ed_rayCount > ed_maxRayCount) then
                              call Driver_abortFlash ("ed_createRays3DCyl: Too many rays! No storage")
                          end if

                          blockID = blockList (block)

                          Px = Lx + w * Rx
                          Py = Ly + w * Ry

                          radiusSquare = Px * Px + Py * Py

                          rayAtCircularCenter = (radiusSquare == 0.0)

                          if (rayAtCircularCenter) then
                              sinphi = 0.0
                              cosphi = 1.0
                          else
                              radius = sqrt (radiusSquare)
                              sinphi = Py / radius
                              cosphi = Px / radius
                          end if

                          RsizeInv = 1.0 / sqrt (Rx * Rx + Ry * Ry + Rz * Rz)

                          uRx = Rx * RsizeInv           ! 3D ray unit vector along global x-axis
                          uRy = Ry * RsizeInv           ! 3D ray unit vector along global y-axis
                          uRz = Rz * RsizeInv           ! 3D ray unit vector along global z-axis

                          raySpeed = ed_speedOfLight

                          velR = (uRx * cosphi + uRy * sinphi) * raySpeed          ! in cm/s
                          velP = (uRy * cosphi - uRx * sinphi) * raySpeed          ! in cm/s
                          velZ =                           uRz * raySpeed          ! in cm/s

                          rayWeight = ed_beamCrossSectionWeight (functionType,             &
                                                                 x  = eTx,                 &
                                                                 y  = eTy,                 &
                                                                 Cx = gaussianCenterMajor, &
                                                                 Cy = gaussianCenterMinor, &
                                                                 Rx = gaussianRadiusMajor, &
                                                                 Ry = gaussianRadiusMinor, &
                                                                 P  = gaussianExponent     )

                          if (radial3Dcontraction) then
                              rayWeight = rayWeight * ed_beamCrossSectionWeight ('radialweighted2D',         &
                                                                                 x  = eTx,                   &
                                                                                 y  = eTy,                   &
                                                                                 Cx = radial3DcenterX,       &
                                                                                 Cy = radial3DcenterY,       &
                                                                                 P  = radial3DtiltingFactor  )
                          end if

                          if (gridType == 'radial2D') then
                              rayWeight = rayWeight * ed_beamCrossSectionWeight ('radialweighted2D',         &
                                                                                 x  = eTx,                   &
                                                                                 y  = eTy * beamAspectRatio, &
                                                                                 Cx = 0.0,                   &
                                                                                 Cy = 0.0,                   &
                                                                                 P  = 1.0                    )
                          end if

                          powerFraction = rayWeight * gridWeightInv
                          rayPower = beamPower * powerFraction * symmetryMultiplier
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
!
                          if (blockFaceMinR) then
                              rayR = rminBlock + cellWallThicknessRhalf
                          else if (blockFaceMaxR) then
                              rayR = rmaxBlock - cellWallThicknessRhalf
                          end if

                          if (blockFaceMinZ) then
                              rayZ = zminBlock + cellWallThicknessZhalf
                          else if (blockFaceMaxZ) then
                              rayZ = zmaxBlock - cellWallThicknessZhalf
                          end if

                          if (blockFaceMinP) then
                              rayP = pminBlock + cellWallThicknessPhalf
                          else if (blockFaceMaxP) then
                              rayP = pmaxBlock - cellWallThicknessPhalf
                          end if

                          ed_rays (RAY_BLCK,ed_rayCount) = real (blockID)
                          ed_rays (RAY_BEAM,ed_rayCount) = real (beamID)      ! can be +ve or -ve
                          ed_rays (RAY_PROC,ed_rayCount) = real (ed_globalMe)
                          ed_rays (RAY_POSX,ed_rayCount) = rayR               ! in cm
                          ed_rays (RAY_POSY,ed_rayCount) = rayP               ! in rad
                          ed_rays (RAY_POSZ,ed_rayCount) = rayZ               ! in cm
                          ed_rays (RAY_VELX,ed_rayCount) = velR               ! in cm/s
                          ed_rays (RAY_VELY,ed_rayCount) = velP               ! in cm/s
                          ed_rays (RAY_VELZ,ed_rayCount) = velZ               ! in cm/s
                          ed_rays (RAY_POWR,ed_rayCount) = rayPower
                          ed_rays (RAY_DENC,ed_rayCount) = beamCriticalDensity

                          ed_energyInTimestep = ed_energyInTimestep + rayPower * timeStep

                          exit

                      end if                                      ! ray reflection condition
                  end if                                          ! ray in block
               end do                                             ! block loop
            end do                                                ! individual grid points loop

            usedGridPoints = usedGridPoints + nGridPoints

         end do                                                   ! array of grid points loop

         if (usedGridPoints /= nRaysBeam) then
             call Driver_abortFlash ("ed_createRays3DCyl: # of rays / beam grid points mismatch !")
         end if

     end if                                                       ! active beam
  end do                                                          ! beam loop
!
!
!     ...Deallocate block bounding box and block boundary storage array.
!
!
  deallocate (xGrid)
  deallocate (yGrid)
  deallocate (blockBndBox)
  deallocate (blockBoundaryNoEntry)
!
!
!     ...Ready!
!
!
  return

contains

real function phiRad (x,y,r,delta)
  implicit none
  real, intent (in) :: x,y,r,delta
  phiRad = PI + sign(1.0,y) * (acos (x/max(r,delta)) - PI)  ! phi in range [0-2pi]
  return
end function phiRad

end subroutine ed_createRays3DCyl
