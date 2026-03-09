!!****if* source/physics/sourceTerms/EnergyDeposition/EnergyDepositionMain/Laser/LaserRayTrace/CellAverage/ed_traceBlockRays3DCyl
!!
!! NAME
!!
!!  ed_traceBlockRays3DCyl
!!
!! SYNOPSIS
!!
!!  call ed_traceBlockRays3DCyl (real    (in)    :: timeStep,
!!                               integer (in)    :: rayFirst
!!                               integer (in)    :: rayLast,
!!                               integer (in)    :: iminBlock,
!!                               integer (in)    :: imaxBlock,
!!                               integer (in)    :: jminBlock,
!!                               integer (in)    :: jmaxBlock,
!!                               integer (in)    :: kminBlock,
!!                               integer (in)    :: kmaxBlock,
!!                               real    (in)    :: rminBlock,
!!                               real    (in)    :: rmaxBlock,
!!                               real    (in)    :: zminBlock,
!!                               real    (in)    :: zmaxBlock,
!!                               real    (in)    :: pminBlock,
!!                               real    (in)    :: pmaxBlock,
!!                               real    (in)    :: deltaR,
!!                               real    (in)    :: deltaZ,
!!                               real    (in)    :: deltaP,
!!                               real    (in)    :: deltaInvR,
!!                               real    (in)    :: deltaInvZ,
!!                               real    (in)    :: deltaInvP,
!!                               logical (in)    :: blockReflectMaxR,
!!                               logical (in)    :: blockReflectMinZ,
!!                               logical (in)    :: blockReflectMaxZ,
!!                               real    (inout) :: cellEnergyDepot (:,:,:),
!!                               real    (inout) :: cellIntensityDepot (:,:,:))
!!
!! DESCRIPTION
!!
!!  Traces the movement of the current collection of active rays through one block
!!  for 3D cylindrical geometries. On exit, each ray has either:
!!
!!            i)  reached a different (yet unknown) block
!!           ii)  has been absorbed -> is nonexistent
!!          iii)  has reached the domain boundary and exited -> is nonexistent.
!!
!! ARGUMENTS
!!
!!  timeStep         : current timestep value
!!  rayFirst         : first ray index to be considered
!!  rayLast          : last ray index to be considered
!!  iminBlock        : minimum cell i-index limit defining the interior block
!!  imaxBlock        : maximum cell i-index limit defining the interior block
!!  jminBlock        : minimum cell j-index limit defining the interior block
!!  jmaxBlock        : maximum cell j-index limit defining the interior block
!!  kminBlock        : minimum cell k-index limit defining the interior block
!!  kmaxBlock        : maximum cell k-index limit defining the interior block
!!  rminBlock        : minimum radial coordinate limit of the block
!!  rmaxBlock        : maximum radial coordinate limit of the block
!!  zminBlock        : minimum z-coordinate limit of the block
!!  zmaxBlock        : maximum z-coordinate limit of the block
!!  pminBlock        : minimum angular coordinate limit of the block
!!  pmaxBlock        : maximum angular coordinate limit of the block
!!  deltaR           : the cell's radial dimension
!!  deltaZ           : the cell's z-dimension
!!  deltaP           : the cell's angular dimension
!!  deltaInvR        : inverse of the cell's radial dimension
!!  deltaInvZ        : inverse of the cell's z-dimension
!!  deltaInvP        : inverse of the cell's angular dimension
!!  blockReflectMaxR : is the block boundary on the maximum radial side reflective ?
!!  blockReflectMinZ : is the block boundary on the minimum z-side reflective ?
!!  blockReflectMaxZ : is the block boundary on the maximum z-side reflective ?
!!  cellEnergyDepot  : array collecting the ray energy deposition for each cell
!!
!! NOTES
!!        
!!  The code allows for threading to be used on the outer ray trace loop.
!!  The paths of the rays are computed using the geometric optics approximation. 
!!  The block indices i,j,k are associated as follows:
!!
!!                    i -> radial part  (R)
!!                    j -> axial part   (z)
!!                    k -> angular part (phi)
!!
!!  Contains real functions RK2 and RK2error, which calculate a midpoint RK2 step
!!  and it's error when performing two half time steps.
!!
!!***

subroutine ed_traceBlockRays3DCyl (timeStep,                          &
                                   rayFirst,  rayLast,                &
                                   iminBlock, imaxBlock,              &
                                   jminBlock, jmaxBlock,              &
                                   kminBlock, kmaxBlock,              &
                                   rminBlock, rmaxBlock,              &
                                   zminBlock, zmaxBlock,              &
                                   pminBlock, pmaxBlock,              &
                                   deltaR, deltaZ, deltaP,            &
                                   deltaInvR, deltaInvZ, deltaInvP,   &
                                   blockReflectMaxR,                  &
                                   blockReflectMinZ,                  &
                                   blockReflectMaxZ,                  &
                                                     cellEnergyDepot, &
                                                   cellIntensityDepot ) 

  use EnergyDeposition_data,  ONLY : ed_Boltzmann,                   &
                                     ed_cellCenters,                 &
                                     ed_cellDensity,                 &
                                     ed_cellEdges,                   &
                                     ed_cellGradNele,                &
                                     ed_cellGradTele,                &
                                     ed_cellNele,                    &
                                     ed_cellStepTolerance,           &
                                     ed_cellTele,                    &
                                     ed_cellTimeEnergyDeposition,    &
                                     ed_cellVolume,                  &
                                     ed_cellZbar,                    &
                                     ed_cellWallThicknessX,          & ! 3D cyl radial  r
                                     ed_cellWallThicknessY,          & ! 3D cyl axial   z
                                     ed_cellWallThicknessZ,          & ! 3D cyl angular phi
                                     ed_depoVarIsPerMass,            &
                                     ed_electronMass,                &
                                     ed_electronCharge,              &
                                     ed_energyOutTimestep,           &
                                     ed_infiniteTime,                &
                                     ed_irradVar
  use EnergyDeposition_data,  ONLY : ed_laserIOMaxNumberOfPositions, &
                                     ed_laserIOMaxNumberOfRays,      &
                                     ed_laserIONumberOfPositions,    &
                                     ed_laserIONumberOfRaysWritten,  &
                                     ed_laserIORayFrequency,         &
                                     ed_laserIORayPositions,         &
                                     ed_laserIORayPower,             &
                                     ed_laserIORayTags,              &
                                     ed_laserIOWrite,                &
                                     ed_rayHitsNonNeighborBlock,     &
                                     ed_rays,                        &
                                     ed_raysMovedIntoDomain,         &
                                     ed_rayZeroPower,                &
                                     ed_speedOfLightSquared,         &
                                     ed_unitRoundoff,                &
                                     ed_velocityStepTolerance,       &
                                     ed_xminDomain,                  & ! 3D cyl   r(min)
                                     ed_xmaxDomain,                  & ! 3D cyl   r(max)
                                     ed_yminDomain,                  & ! 3D cyl   z(min)
                                     ed_ymaxDomain,                  & ! 3D cyl   z(max)
                                     ed_zminDomain,                  & ! 3D cyl phi(min)
                                     ed_zmaxDomain                     ! 3D cyl phi(max)

  use Driver_interface,       ONLY : Driver_abortFlash

  use ed_interface,           ONLY : ed_CoulombFactor,             &
                                     ed_exitAngleLineCircle2Dpol,  &
                                     ed_inverseBremsstrahlungRate, &
                                     ed_time2FacesLinearPath1D,    &
                                     ed_time2FacesParabolicPath1D

  use ed_commInterface,       ONLY : ed_commProgressTransport, &
                                     ed_commHandleOffBlkRay,   &
                                     ed_commIncrementDeadRays

  use Grid_interface,         ONLY : Grid_getDomainBC

  implicit none

#include "constants.h"
#include "Flash.h"
#include "EnergyDeposition.h"

  real,    intent (in)    :: timeStep
  integer, intent (in)    :: rayFirst,  rayLast   
  integer, intent (in)    :: iminBlock, imaxBlock
  integer, intent (in)    :: jminBlock, jmaxBlock
  integer, intent (in)    :: kminBlock, kmaxBlock
  real,    intent (in)    :: rminBlock, rmaxBlock
  real,    intent (in)    :: zminBlock, zmaxBlock
  real,    intent (in)    :: pminBlock, pmaxBlock
  real,    intent (in)    :: deltaR, deltaZ, deltaP
  real,    intent (in)    :: deltaInvR, deltaInvZ, deltaInvP
  logical, intent (in)    :: blockReflectMaxR
  logical, intent (in)    :: blockReflectMinZ
  logical, intent (in)    :: blockReflectMaxZ
  real,    intent (inout) :: cellEnergyDepot (iminBlock:imaxBlock,jminBlock:jmaxBlock,kminBlock:kmaxBlock)
  real,    intent (inout),OPTIONAL &
                          :: cellIntensityDepot (iminBlock:      ,jminBlock:         ,kminBlock:)

  logical :: blockFaceMinR, blockFaceMaxR
  logical :: blockFaceMinZ, blockFaceMaxZ
  logical :: blockFaceMinP, blockFaceMaxP
  logical :: cellFaceMinR,  cellFaceMaxR
  logical :: cellFaceMinZ,  cellFaceMaxZ
  logical :: cellFaceMinP,  cellFaceMaxP
  logical :: crossR, crossZ, crossP
  logical :: distFailure
  logical :: inDomain, inBlock
  logical :: newCell, outOfCell
  logical :: onBlockBoundaryCell
  logical :: rayCrossesBoundaryR, rayCrossesBoundaryZ, rayCrossesBoundaryP
  logical :: rayOutOfBlock
  logical :: reflectR, reflectZ, reflectP
  logical :: stationaryRay
  logical :: velReq0, velRgt0, velRlt0
  logical :: velZeq0, velZgt0, velZlt0
  logical :: velPeq0, velPgt0, velPlt0
  logical :: writeRay

  integer :: errorPos
  integer :: i,j,k
  integer :: ip,jp,kp
  integer :: nRayWritePositions
  integer :: numDeadRays
  integer :: ray, rayBeam, rayTag, rayWriteIndex

  integer :: tag, rayBlock

  real    :: a,b,c,d
  real    :: accR, accZ, accP, accPinvR
  real    :: angularPosition, radialPosition
  real    :: c2div1nc, c2div2nc, c2div4nc
  real    :: cellDensity
  real    :: cellEnergy
  real    :: cellMass
  real    :: cellPower
  real    :: cellRadEnergy
  real    :: cellStepErrorR, cellStepErrorP
  real    :: cellVolume, cellVolumeInv
  real    :: cellWallThicknessR, cellWallThicknessZ, cellWallThicknessP
  real    :: cellWallThicknessRhalf, cellWallThicknessZhalf, cellWallThicknessPhalf
  real    :: cellZbar
  real    :: centerCellR, centerCellZ, centerCellP
  real    :: centerNele, centerNeleNew, centerNeleOld, centerTele
  real    :: crossTime
  real    :: dist2minR, dist2minZ, dist2minP
  real    :: dist2maxR, dist2maxZ, dist2maxP
  real    :: distR, distZ, distP
  real    :: distRNew, distZNew, distPNew
  real    :: distROld, distZOld, distPOld
  real    :: dvrt, dvpt
  real    :: gradNeleR, gradNeleZ, gradNeleP
  real    :: gradNeleRNew, gradNeleZNew, gradNelePNew
  real    :: gradNeleROld, gradNeleZOld, gradNelePOld
  real    :: gradTeleR, gradTeleZ, gradTeleP
  real    :: errorMax
  real    :: integral
  real    :: invR
  real    :: lmnP, lmxP
  real    :: lnLambda
  real    :: Nele, NeleNew, NeleOld, Tele
  real    :: nu
  real    :: nudgeR, nudgeZ, nudgeP
  real    :: powerLossFactor
  real    :: qdrR, qdrP
  real    :: R,S,U,W
  real    :: rayCritDens, rayCritDensInv
  real    :: rayPower
  real    :: rayR, rayZ, rayP
  real    :: rminCell, zminCell, pminCell
  real    :: rmaxCell, zmaxCell, pmaxCell
  real    :: stepTime, stepTimeHalf
  real    :: timeR, timeZ, timeP
  real    :: twoPi
  real    :: velR, velZ, velP, velPinvR, velRhalf, velSum
  real    :: vnewFactor, vnewSqr

  real    :: vector (1:4)

  logical :: domainPeriodicY
  integer :: domainBC(LOW:HIGH,1:MDIM)

  real, parameter :: GaussianRoot1 = 1.577350269189626         ! is 1 + 1/sqrt(3) for integration limits [0,1]
  real, parameter :: GaussianRoot2 = 4.226497308103742e-01     ! is 1 - 1/sqrt(3) for integration limits [0,1]
  real, parameter :: third         = 1.0 / 3.0
!
!
!     ...Define some variables.
!
!
  tag = 0

  numDeadRays = 0

  twoPi = PI + PI
  cellStepErrorR         = deltaR * ed_cellStepTolerance
  cellStepErrorP         = deltaP * ed_cellStepTolerance
  cellWallThicknessR     = ed_cellWallThicknessX           !
  cellWallThicknessP     = ed_cellWallThicknessZ           ! to make the code more readable
  cellWallThicknessZ     = ed_cellWallThicknessY           !
  cellWallThicknessRhalf = 0.5 * cellWallThicknessR
  cellWallThicknessPhalf = 0.5 * cellWallThicknessP
  cellWallThicknessZhalf = 0.5 * cellWallThicknessZ

  call Grid_getDomainBC(domainBC)
  domainPeriodicY = (domainBC(LOW,JAXIS) == PERIODIC)
!
!
!     ...Outer (threaded) loop over all rays associated with the current block.
!
!
!$omp do schedule (dynamic)
  do ray = rayFirst , rayLast

     call ed_commProgressTransport ()

     rayBlock       = int (ed_rays (RAY_BLCK,ray))
     rayBeam        = int (ed_rays (RAY_BEAM,ray))
     rayTag         = int (ed_rays (RAY_TAGS,ray))
     rayR           =      ed_rays (RAY_POSX,ray)   ! > 0 due to nudging
     rayP           =      ed_rays (RAY_POSY,ray)   ! is between (0-2pi) due to nudging
     rayZ           =      ed_rays (RAY_POSZ,ray)
     velR           =      ed_rays (RAY_VELX,ray)
     velP           =      ed_rays (RAY_VELY,ray)   ! is in cm/s (not in rad/s)
     velZ           =      ed_rays (RAY_VELZ,ray)
     rayPower       =      ed_rays (RAY_POWR,ray)
     rayCritDens    =      ed_rays (RAY_DENC,ray)
     rayCritDensInv = 1.0 / rayCritDens

     c2div1nc = ed_speedOfLightSquared * rayCritDensInv
     c2div4nc = 0.25 * c2div1nc
     c2div2nc = c2div4nc + c2div4nc

     if (rayTag == tag) then
      write (*,*) ' rayTag       = ',rayTag
      write (*,*) ' rayBlock     = ',rayBlock
      write (*,*) ' rayR (init)  = ',rayR
      write (*,*) ' rayP (init)  = ',rayP
      write (*,*) ' rayZ (init)  = ',rayZ
      write (*,*) ' deltaR       = ',deltaR
      write (*,*) ' deltaP       = ',deltaP
      write (*,*) ' cellStepErrorR         = ',cellStepErrorR
      write (*,*) ' cellStepErrorP         = ',cellStepErrorP
      write (*,*) ' cellWallThicknessRhalf = ',cellWallThicknessRhalf
      write (*,*) ' cellWallThicknessPhalf = ',cellWallThicknessPhalf
      write (*,*) ' cellWallThicknessZhalf = ',cellWallThicknessZhalf
     end if
!
!
!     ...Decide, if we should write this ray out. If the case, start the writeout procedure.
!        If threading is done, the ray writing index must be protected from incrementation
!        by another thread and is saved in a local thread variable.
!
!
     writeRay = ed_laserIOWrite

     if (writeRay) then
         writeRay = mod (rayTag, ed_laserIORayFrequency) == 0
         if (writeRay) then
             !$omp critical (WriteRayIndex)
                   writeRay = ed_laserIONumberOfRaysWritten < ed_laserIOMaxNumberOfRays
                   if (writeRay) then
                       ed_laserIONumberOfRaysWritten = ed_laserIONumberOfRaysWritten + 1
                       rayWriteIndex = ed_laserIONumberOfRaysWritten
                   end if
             !$omp end critical (WriteRayIndex)
         end if
     end if

     if (writeRay) then
         nRayWritePositions = 0
         ed_laserIORayTags (rayWriteIndex) = rayTag
     end if
!
!
!     ...Find the indices (i,j,k) of the initial cell through which the ray will
!        enter the block. We know for sure that the ray enters the block, because
!        otherwise it would not be on the current block list. Check, on which of
!        the six possible 3D cylindrical faces the ray currently is.
!
!
     rayOutOfBlock =     (rayR < rminBlock) &
                    .or. (rayR > rmaxBlock) &
                    .or. (rayZ < zminBlock) &
                    .or. (rayZ > zmaxBlock) &
                    .or. (rayP < pminBlock) &
                    .or. (rayP > pmaxBlock)

     if (rayOutOfBlock) then
         call dumpBlockInfo ()
         call dumpRayInfo   ()
         call Driver_abortFlash ('[ed_traceBlockRays3DCyl] ERROR: ray found out of block')
     end if

     dist2minR = rayR - rminBlock
     dist2maxR = rmaxBlock - rayR
     dist2minZ = rayZ - zminBlock
     dist2maxZ = zmaxBlock - rayZ
     dist2minP = rayP - pminBlock
     dist2maxP = pmaxBlock - rayP

     distFailure =      min (dist2minR, dist2maxR) > cellWallThicknessR  &
                  .and. min (dist2minZ, dist2maxZ) > cellWallThicknessZ  &
                  .and. min (dist2minP, dist2maxP) > cellWallThicknessP

     if (distFailure) then
         write (*,*) ' dist2minR = ',dist2minR
         write (*,*) ' dist2maxR = ',dist2maxR
         write (*,*) ' dist2minP = ',dist2minP
         write (*,*) ' dist2maxP = ',dist2maxP
         write (*,*) ' dist2minZ = ',dist2minZ
         write (*,*) ' dist2maxZ = ',dist2maxZ
         write (*,*) ' cellWallThicknessR = ',cellWallThicknessR
         write (*,*) ' cellWallThicknessP = ',cellWallThicknessP
         write (*,*) ' cellWallThicknessZ = ',cellWallThicknessZ
         call dumpBlockInfo ()
         call dumpRayInfo   ()
         call Driver_abortFlash ('[ed_traceBlockRays3DCyl] ERROR: ray too far inside the block')
     end if

     i = iminBlock + int ( (rayR - rminBlock) * deltaInvR )
     j = jminBlock + int ( (rayZ - zminBlock) * deltaInvZ )
     k = kminBlock + int ( (rayP - pminBlock) * deltaInvP )

     onBlockBoundaryCell = (     (i == iminBlock) &
                            .or. (i == imaxBlock) &
                            .or. (j == jminBlock) &
                            .or. (j == jmaxBlock) &
                            .or. (k == kminBlock) &
                            .or. (k == kmaxBlock) )

     if (.not.onBlockBoundaryCell) then
          call Driver_abortFlash ('[ed_traceBlockRays3DCyl] ERROR: ray not in a block boundary cell')
     end if

     rminCell = ed_cellEdges (i  ,1)
     rmaxCell = ed_cellEdges (i+1,1)
     zminCell = ed_cellEdges (j  ,2)
     zmaxCell = ed_cellEdges (j+1,2)
     pminCell = ed_cellEdges (k  ,3)
     pmaxCell = ed_cellEdges (k+1,3)

     dist2minR = abs (rminCell - rayR)
     dist2maxR = abs (rmaxCell - rayR)
     dist2minZ = abs (zminCell - rayZ)
     dist2maxZ = abs (zmaxCell - rayZ)
     dist2minP = abs (pminCell - rayP)
     dist2maxP = abs (pmaxCell - rayP)

     cellFaceMinR = (dist2minR <= cellWallThicknessRhalf)
     cellFaceMaxR = (dist2maxR <= cellWallThicknessRhalf)
     cellFaceMinZ = (dist2minZ <= cellWallThicknessZhalf)
     cellFaceMaxZ = (dist2maxZ <= cellWallThicknessZhalf)
     cellFaceMinP = (dist2minP <= cellWallThicknessPhalf)
     cellFaceMaxP = (dist2maxP <= cellWallThicknessPhalf)
!
!
!     ...Make sure the ray is also properly nudged into the corresponding 3D cylindrical cell.
!
!
     if (cellFaceMinR) rayR = rminCell + cellWallThicknessRhalf
     if (cellFaceMaxR) rayR = rmaxCell - cellWallThicknessRhalf
     if (cellFaceMinZ) rayZ = zminCell + cellWallThicknessZhalf
     if (cellFaceMaxZ) rayZ = zmaxCell - cellWallThicknessZhalf
     if (cellFaceMinP) rayP = pminCell + cellWallThicknessPhalf
     if (cellFaceMaxP) rayP = pmaxCell - cellWallThicknessPhalf

     velReq0 = (velR == 0.0)
     velZeq0 = (velZ == 0.0)
     velPeq0 = (velP == 0.0)

     stationaryRay = (velReq0 .and. velZeq0 .and. velPeq0)

     if (stationaryRay) then
         call Driver_abortFlash ('[ed_traceBlockRays3DCyl] ERROR: stationary ray at a block face boundary')
     end if
!
!
!     ...Get extra needed info about the initial cell (i,j,k).
!
!
     cellZbar    = ed_cellZbar    (i,j,k)
     cellDensity = ed_cellDensity (i,j,k)
     cellVolume  = ed_cellVolume  (i,j,k)
     cellMass    = cellDensity * cellVolume
     centerCellR = ed_cellCenters (i,1)
     centerCellZ = ed_cellCenters (j,2)
     centerCellP = ed_cellCenters (k,3)
     centerNele  = ed_cellNele     (  i,j,k)
     centerTele  = ed_cellTele     (  i,j,k)
     gradNeleR   = ed_cellGradNele (1,i,j,k)  ! in # of electrons / cm^4
     gradNeleZ   = ed_cellGradNele (2,i,j,k)  ! in # of electrons / cm^4
     gradNeleP   = ed_cellGradNele (3,i,j,k)  ! in # of electrons / (rad cm^3)
     gradTeleR   = ed_cellGradTele (1,i,j,k)  ! in K / cm
     gradTeleZ   = ed_cellGradTele (2,i,j,k)  ! in K / cm
     gradTeleP   = ed_cellGradTele (3,i,j,k)  ! in K / rad
!
!
!     ...If the ray is initiating its tracing through the domain (indicated by a negative
!        beam ID number), adjust the initial velocity components according to the initial
!        electron number density encountered. If it is greater than the critical density,
!        the ray will reflect and not enter the domain. Calculate the electron number density
!        at the current ray position in the (i,j,k) cell via interpolation from the
!        corresponding gradient values. If this value becomes negative, the calculation must
!        be stopped.
!
!
     if (rayBeam < 0) then                                     ! is ray about to enter domain?

         distR = rayR - centerCellR         ! in cm
         distZ = rayZ - centerCellZ         ! in cm
         distP = rayP - centerCellP         ! in rad

         Nele = centerNele  +  gradNeleR * distR  +  gradNeleZ * distZ  +  gradNeleP * distP

         if (Nele < 0.0) then
             call Driver_abortFlash ('[ed_traceBlockRays3DCyl] ERROR: Nele < 0 for a cell (initial)')
         end if

         vnewFactor = 1.0 - Nele * rayCritDensInv              ! the adjustment factor (square)

         if (vnewFactor > 0.0) then                            ! ray will enter domain
             vnewFactor = sqrt (vnewFactor)                    ! the adjustment factor
             velR = velR * vnewFactor                          ! new velocity component
             velP = velP * vnewFactor                          ! new velocity component
             velZ = velZ * vnewFactor                          ! new velocity component
             ed_rays (RAY_BEAM,ray) = abs (rayBeam)            ! ray is in domain as of now
         else
             ed_rays (RAY_BEAM,ray) = abs (rayBeam)            ! mark ray as having touched domain
             ed_rays (RAY_BLCK,ray) = real (RAY_OUTDOMAIN)     ! but it cannot propagate into domain
             cycle                                             ! take next ray
         end if

     end if
!
!
!     ...We are ready to follow the ray's path through all the 3D cylindrical cells of the
!        current block. The current cell indices (i,j,k) and the previous cell indices
!        (ip,jp,kp) will be updated as we move through the block. In case a laser IO is
!        performed on the rays, store the initial ray IO data. Note, that the radial and
!        angular position of the ray is within allowed domain limits.
!
!
     if (writeRay) then
         nRayWritePositions = nRayWritePositions + 1
         if(nRayWritePositions <= ed_laserIOMaxNumberOfPositions) then
            ed_laserIONumberOfPositions (rayWriteIndex                           ) = nRayWritePositions
            ed_laserIORayPower          (rayWriteIndex, nRayWritePositions       ) = rayPower
            ed_laserIORayPositions      (rayWriteIndex, nRayWritePositions, IAXIS) = rayR
            ed_laserIORayPositions      (rayWriteIndex, nRayWritePositions, JAXIS) = rayZ
            ed_laserIORayPositions      (rayWriteIndex, nRayWritePositions, KAXIS) = rayP
         end if
     end if

     if (rayTag == tag) then
      write (*,*) ' rayTag       = ',rayTag
      write (*,*) ' i,j,k        = ',i,j,k
      write (*,*) ' velR         = ',velR
      write (*,*) ' velP         = ',velP
      write (*,*) ' velZ         = ',velZ
      write (*,*) ' rayR         = ',rayR
      write (*,*) ' rayP         = ',rayP
      write (*,*) ' rayZ         = ',rayZ
      write (*,*) ' rminBlock    = ',rminBlock
      write (*,*) ' rmaxBlock    = ',rmaxBlock
      write (*,*) ' pminBlock    = ',pminBlock
      write (*,*) ' pmaxBlock    = ',pmaxBlock
      write (*,*) ' zminBlock    = ',zminBlock
      write (*,*) ' zmaxBlock    = ',zmaxBlock
      write (*,*) ' rminCell     = ',rminCell
      write (*,*) ' rmaxCell     = ',rmaxCell
      write (*,*) ' pminCell     = ',pminCell
      write (*,*) ' pmaxCell     = ',pmaxCell
      write (*,*) ' zminCell     = ',zminCell
      write (*,*) ' zmaxCell     = ',zmaxCell
      write (*,*) ' cellFaceMinR = ',cellFaceMinR
      write (*,*) ' cellFaceMaxR = ',cellFaceMaxR
      write (*,*) ' cellFaceMinP = ',cellFaceMinP
      write (*,*) ' cellFaceMaxP = ',cellFaceMaxP
      write (*,*) ' cellFaceMinZ = ',cellFaceMinZ
      write (*,*) ' cellFaceMaxZ = ',cellFaceMaxZ
      write (*,*) ' ------------------------------ '
     end if
!
!
!-------------------- Loop following ray through cells in block --------------------------------------------
!
!
     do                                ! indefinite loop through the block cells
                                       ! will be broken (exit) by the various conditions
                                       ! of the ray (no power, out of domain, etc)
!
!
!     ...The ray is being refracted through the cell. We have to follow its path through
!        the cell (i,j,k) and determine its exit cell. At that point the previous cell
!        becomes simply the current cell, that is cell (ip,jp,kp) = cell (i,j,k) and
!        the loop is closed.
!
!
        accR = - c2div2nc * gradNeleR        ! radial acceleration in cm/s^2
        accZ = - c2div2nc * gradNeleZ        ! linear acceleration in z-direction in cm/s^2
        accP = - c2div2nc * gradNeleP        ! angular acceleration in cm^2/s^2
        invR = 1.0 / rayR                    ! rayR should never be zero due to nudging

        velPinvR = velP * invR
        velRhalf = velR * 0.5

        dvrt = accR + velP * velPinvR        ! this is dvr/dt
        dvpt = (accP - velR * velP) * invR   ! this is dvp/dt

        qdrR = dvrt
        qdrP = dvpt * invR
        lmnP = (velP - velRhalf * (pminCell - rayP)) * invR
        lmxP = (velP - velRhalf * (pmaxCell - rayP)) * invR
!
!
!     ...Solve first the RK2 quadratic (parabolic) time equations to find out when the ray will hit
!        the next cell face. Next solve the intermediate state (linear) time equations to confine
!        the intermediate state to stay in the cell. Take the overall minimum time.
!
!
        timeR =      ed_time2FacesParabolicPath1D (rayR, velR, qdrR, rminCell, rmaxCell, ed_infiniteTime)
        timeZ =      ed_time2FacesParabolicPath1D (rayZ, velZ, accZ, zminCell, zmaxCell, ed_infiniteTime)
        timeP = min (ed_time2FacesParabolicPath1D (rayP, lmnP, qdrP, pminCell, pminCell, ed_infiniteTime), &
                     ed_time2FacesParabolicPath1D (rayP, lmxP, qdrP, pmaxCell, pmaxCell, ed_infiniteTime))

        crossTime = min (timeR, timeZ, timeP)

        timeR = ed_time2FacesLinearPath1D (rayR, velRhalf      , rminCell, rmaxCell, ed_infiniteTime)
        timeZ = ed_time2FacesLinearPath1D (rayZ, velZ     * 0.5, zminCell, zmaxCell, ed_infiniteTime)
        timeP = ed_time2FacesLinearPath1D (rayP, velPinvR * 0.5, pminCell, pmaxCell, ed_infiniteTime)

        crossTime = min (crossTime, timeR, timeZ, timeP)

        if (crossTime == ed_infiniteTime .or. crossTime == 0.0) then
            call Driver_abortFlash ('[ed_traceBlockRays3DCyl] ERROR: infinite/zero crossing time for a cell')
        end if
!
!
!     ...Check the RK2 error and estimate (if needed) the safe stepping time.
!
!
        velSum = abs (velR) + abs (velP) + abs (velZ)

        vector (1) = cellStepErrorR
        vector (2) = velSum * ed_velocityStepTolerance
        vector (3) = cellStepErrorP
        vector (4) = velSum * ed_velocityStepTolerance

        errorMax = maxval (RK2error (rayR,velR,rayP,velP,accR,accP,dvrt,dvpt,crossTime) / vector)

        if (errorMax > 1.0) then
            stepTime = 0.9 * crossTime * ((1.0 / errorMax) ** third)
        else
            stepTime = crossTime
        end if

        stepTimeHalf = 0.5 * stepTime

     if (rayTag == tag) then
      write (*,*) ' accR         = ',accR
      write (*,*) ' accP         = ',accP
      write (*,*) ' accZ         = ',accZ
      write (*,*) ' timeR        = ',timeR
      write (*,*) ' timeP        = ',timeP
      write (*,*) ' timeZ        = ',timeZ
      write (*,*) ' speed        = ',sqrt (velR * velR + velP * velP)
      write (*,*) ' errorMax     = ',errorMax
      write (*,*) ' crossTime    = ',crossTime
      write (*,*) ' stepTime     = ',stepTime
      write (*,*) ' rminCell     = ',rminCell
      write (*,*) ' rmaxCell     = ',rmaxCell
      write (*,*) ' pminCell     = ',pminCell
      write (*,*) ' pmaxCell     = ',pmaxCell
      write (*,*) ' zminCell     = ',zminCell
      write (*,*) ' zmaxCell     = ',zmaxCell
     end if
!
!
!     ...We found a reasonable stepping time, either to a particular cell face or to a point
!        within the cell. Calculate the power deposition as the ray traverses the cell to that
!        point using the power ODE and the initial electron number density and electron temperature
!        values for evaluation of the inverse Bremsstrahlungsrate. If the remaining ray power is
!        considered to have reached a 'zero' value, mark the ray as nonexistent and exit the
!        indefinite loop.
!
!        An simple option for calculating the power deposition integral exists, in which that
!        integral is calculated assuming a fixed inverse Bremsstrahlungsrate based only on cell
!        center electron number density and temperature.
!
!
        if (ed_cellTimeEnergyDeposition) then

            lnLambda = ed_CoulombFactor (cellZbar,          &
                                         ed_electronCharge, &
                                         ed_Boltzmann,      &
                                         centerTele,        &
                                         centerNele         )

            nu = ed_inverseBremsstrahlungRate (cellZbar,          &
                                               ed_electronCharge, &
                                               ed_electronMass,   &
                                               ed_Boltzmann,      &
                                               centerTele,        &
                                               centerNele,        &
                                               rayCritDens,       &
                                               lnLambda           )

        else

            distR = rayR - centerCellR         ! in cm
            distZ = rayZ - centerCellZ         ! in cm
            distP = rayP - centerCellP         ! in rad

            Nele = centerNele  +  gradNeleR * distR  +  gradNeleZ * distZ  +  gradNeleP * distP
            Tele = centerTele  +  gradTeleR * distR  +  gradTeleZ * distZ  +  gradTeleP * distP

            if (Nele <= 0.0) then
                call Driver_abortFlash ('[ed_traceBlockRays3DCyl] ERROR: Nele <= 0 for a cell (power)')
            end if

            if (Tele <= 0.0) then
                call Driver_abortFlash ('[ed_traceBlockRays3DCyl] ERROR: Tele <= 0 for a cell (power)')
            end if

            lnLambda = ed_CoulombFactor (cellZbar,          &
                                         ed_electronCharge, &
                                         ed_Boltzmann,      &
                                         Tele,              &
                                         Nele               )

            nu = ed_inverseBremsstrahlungRate (cellZbar,          &
                                               ed_electronCharge, &
                                               ed_electronMass,   &
                                               ed_Boltzmann,      &
                                               Tele,              &
                                               Nele,              &
                                               rayCritDens,       &
                                               lnLambda           )

        end if

        integral = nu * stepTime
        powerLossFactor = exp (-integral)

        cellPower  = rayPower * (1.0 - powerLossFactor)
        cellEnergy = cellPower * timeStep

        if (ed_depoVarIsPerMass) then
           cellEnergyDepot (i,j,k) = cellEnergyDepot (i,j,k) + cellEnergy / cellMass
        else
           cellEnergyDepot (i,j,k) = cellEnergyDepot (i,j,k) + cellEnergy * cellVolumeInv
        end if

        if (ed_irradVar > 0) then
            if (integral > 1.0E-08) then
                cellRadEnergy    = cellPower / integral * stepTime
            else
                cellRadEnergy    = rayPower * stepTime
            end if
            cellIntensityDepot (i,j,k) = cellIntensityDepot (i,j,k) + cellRadEnergy * cellVolumeInv
        end if

        rayPower = rayPower * powerLossFactor

        if (rayPower <= ed_rayZeroPower) then
            ed_rays (RAY_BLCK,ray) = real (NONEXISTENT)
            numDeadRays = numDeadRays + 1
            exit
        end if
!
!
!     ...Calculate the new 3D cylindrical ray position and velocities and check, if the
!        ray crosses a cell face. In case a laser IO is performed on the rays, store the
!        current ray IO data. Note, that here the ray radial and angular position might
!        lay outside the domain boundaries due to rounding errors. For ray IO data we must
!        make sure that these positions are actually in the domain, since for example a
!        radial position of -0.1 or an angular position of -0.1 radians makes no sense.
!
!
        vector = RK2 (rayR,velR,rayP,velP,accR,accP,dvrt,dvpt,stepTime)

        rayR = vector (1)                                              ! can be < 0
        velR = vector (2)
        rayP = vector (3)                                              ! can lay outside [0-2pi] range
        velP = vector (4)                                              ! in cm/s (not rad/s)
        rayZ = rayZ + (velZ + accZ * stepTimeHalf) * stepTime
        velZ = velZ +  accZ * stepTime

        outOfCell =     (rayR < rminCell - cellWallThicknessRhalf) &    ! for debugging purposes
                   .or. (rayR > rmaxCell + cellWallThicknessRhalf) &    ! will be removed once the
                   .or. (rayZ < zminCell - cellWallThicknessZhalf) &    ! code is running properly
                   .or. (rayZ > zmaxCell + cellWallThicknessZhalf) &
                   .or. (rayP < pminCell - cellWallThicknessPhalf) &
                   .or. (rayP > pmaxCell + cellWallThicknessPhalf)

        if (outOfCell) then
            write (*,*) ' -----------------------------'
            write (*,*) ' rayTag       = ',rayTag
            write (*,*) ' rayBlock     = ',rayBlock
            write (*,*) ' rayR         = ',rayR
            write (*,*) ' rayP         = ',rayP
            write (*,*) ' rayZ         = ',rayZ
            write (*,*) ' rminCell     = ',rminCell
            write (*,*) ' rmaxCell     = ',rmaxCell
            write (*,*) ' pminCell     = ',pminCell
            write (*,*) ' pmaxCell     = ',pmaxCell
            write (*,*) ' zminCell     = ',zminCell
            write (*,*) ' zmaxCell     = ',zmaxCell
            call Driver_abortFlash ('[ed_traceBlockRays3DCyl] ERROR: Stepped out of cell!')
        end if

        dist2minR = abs (rminCell - rayR)
        dist2maxR = abs (rmaxCell - rayR)
        dist2minZ = abs (zminCell - rayZ)
        dist2maxZ = abs (zmaxCell - rayZ)
        dist2minP = abs (pminCell - rayP)
        dist2maxP = abs (pmaxCell - rayP)

        cellFaceMinR = (dist2minR <= cellWallThicknessRhalf)
        cellFaceMaxR = (dist2maxR <= cellWallThicknessRhalf)
        cellFaceMinZ = (dist2minZ <= cellWallThicknessZhalf)
        cellFaceMaxZ = (dist2maxZ <= cellWallThicknessZhalf)
        cellFaceMinP = (dist2minP <= cellWallThicknessPhalf)
        cellFaceMaxP = (dist2maxP <= cellWallThicknessPhalf)

        newCell =     cellFaceMinR &      ! checks, if the ray has hit
                 .or. cellFaceMaxR &      ! one of the cell walls and
                 .or. cellFaceMinZ &      ! could potentially move into
                 .or. cellFaceMaxZ &      ! a new cell
                 .or. cellFaceMinP &
                 .or. cellFaceMaxP

        velRgt0 = (velR  > 0.0)
        velReq0 = (velR == 0.0)
        velRlt0 = (velR  < 0.0)
        velZgt0 = (velZ  > 0.0)
        velZeq0 = (velZ == 0.0)
        velZlt0 = (velZ  < 0.0)
        velPgt0 = (velP  > 0.0)
        velPeq0 = (velP == 0.0)
        velPlt0 = (velP  < 0.0)

        stationaryRay = velReq0 .and. velZeq0 .and. velPeq0

        if (stationaryRay) then
            write (*,*) ' stationary ray detected! Removing it from list ... '
            ed_rays (RAY_BLCK,ray) = real (NONEXISTENT)
            numDeadRays = numDeadRays + 1
            exit
        end if

        if (writeRay) then
            nRayWritePositions = nRayWritePositions + 1
            if(nRayWritePositions <= ed_laserIOMaxNumberOfPositions) then
               radialPosition  = max (0.0,   rayR)
               angularPosition = max (0.0,   rayP)
               angularPosition = min (twoPi, angularPosition)
               ed_laserIONumberOfPositions (rayWriteIndex                           ) = nRayWritePositions
               ed_laserIORayPower          (rayWriteIndex, nRayWritePositions       ) = rayPower
               ed_laserIORayPositions      (rayWriteIndex, nRayWritePositions, IAXIS) = radialPosition
               ed_laserIORayPositions      (rayWriteIndex, nRayWritePositions, JAXIS) = rayZ
               ed_laserIORayPositions      (rayWriteIndex, nRayWritePositions, KAXIS) = angularPosition
            end if
        end if

     if (rayTag == tag) then
      write (*,*) ' velR (new)   = ',velR
      write (*,*) ' velP (new)   = ',velP
      write (*,*) ' velZ (new)   = ',velZ
      write (*,*) ' rayR (new)   = ',rayR
      write (*,*) ' rayP (new)   = ',rayP
      write (*,*) ' rayZ (new)   = ',rayZ
      write (*,*) ' cellFaceMinR = ',cellFaceMinR
      write (*,*) ' cellFaceMaxR = ',cellFaceMaxR
      write (*,*) ' cellFaceMinP = ',cellFaceMinP
      write (*,*) ' cellFaceMaxP = ',cellFaceMaxP
      write (*,*) ' cellFaceMinZ = ',cellFaceMinZ
      write (*,*) ' cellFaceMaxZ = ',cellFaceMaxZ
      write (*,*) ' newCell      = ',newCell
     end if
!
!
!     ...If the ray is currently on a cell face, calculate the cell indices of the new cell where
!        the ray moves into. Again, the ray is (at least) on one of the six faces and moves into the
!        next cell from the current cell, which becomes cell (ip,jp,kp). The ray can be on:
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
!        The variables 'cross(R,Z,P)' indicate, if the ray crosses the corresponding 3D cylindrical
!        cell boundaries and Snell's law has to be applied to the R,Z,P components of the ray's
!        velocity in case of refraction. Note, that if at least one of the 'cross(R,Z,P)' is true,
!        then the ray crosses a cell boundary from cell (ip,jp,kp) to cell (i,j,k).
!
!
        if (newCell) then

            ip = i
            jp = j
            kp = k

            crossR = .false.
            crossZ = .false.
            crossP = .false.

            nudgeR = 0.0
            nudgeZ = 0.0
            nudgeP = 0.0

            if (cellFaceMinR) then
                rayR = rminCell                      ! Note: rayR can be exactly zero here
                nudgeR = + cellWallThicknessRhalf    ! default nudging of staying in cell
                if (velRlt0) then
                    i = i - 1
                    crossR = .true.
                end if
            else if (cellFaceMaxR) then
                rayR = rmaxCell
                nudgeR = - cellWallThicknessRhalf
                if (velRgt0) then
                    i = i + 1
                    crossR = .true.
                end if
            end if

            if (cellFaceMinZ) then
                rayZ = zminCell
                nudgeZ = + cellWallThicknessZhalf
                if (velZlt0) then
                    j = j - 1
                    crossZ = .true.
                end if
            else if (cellFaceMaxZ) then
                rayZ   = zmaxCell
                nudgeZ = - cellWallThicknessZhalf
                if (velZgt0) then
                    j = j + 1
                    crossZ = .true.
                end if
            end if

            if (cellFaceMinP) then
                rayP = pminCell                     ! Note: rayP can be zero radians here
                nudgeP = + cellWallThicknessPhalf
                if (velPlt0) then
                    k = k - 1
                    crossP = .true.
                end if
            else if (cellFaceMaxP) then
                rayP = pmaxCell                     ! Note: rayP can be 2pi radians here
                nudgeP = - cellWallThicknessPhalf
                if (velPgt0) then
                    k = k + 1
                    crossP = .true.
                end if
            end if
!
!
!     ...If the ray is located exactly at the cylindrical axis (radius = 0.0) and it will
!        cross the axis (crossR = true), we need to cross that ray through the cylindrical
!        axis. Only the angular position changes value, while the radial and axial positions
!        stay the same. The radial velocity becomes positive, while the tangential angular
!        and axial velocities stay the same. The ray will be outside of the current block
!        after nudging and the refraction/reflection property of the ray is bypassed.
!        Nudging is only done for the radial position but not for the angular and axial
!        positions. Note that the ray is always considered to exit the current block, even
!        if by chance its new angular position happens to be within the current block.
!        Also, due to the angular jump, the ray might cross into a non-neighboring block
!        inside the domain. To play it safe, we set the non-neighboring block indicator
!        to true, even if the ray happens to be by chance in a neighboring block.
!
!
            if (rayR == 0.0 .and. crossR) then
                rayR = + cellWallThicknessRhalf
                rayP = ed_exitAngleLineCircle2Dpol (rayP, velR, velP)
                velR = abs (velR)
                ed_rayHitsNonNeighborBlock = .true.

  if (rayTag == tag) then
   write (*,*) ' ---- I am here --- '
   write (*,*) ' i,ip = ',i,ip
   write (*,*) ' rayR = ',rayR
   write (*,'(a,es32.18)') ' rayP = ',rayP
   write (*,'(a,es32.18)') ' blockPmax = ',pmaxBlock
   write (*,*) ' rayZ = ',rayZ
   write (*,*) ' velR = ',velR
   write (*,*) ' velP = ',velP
   write (*,*) ' velZ = ',velZ
   write (*,*) ' crossP = ',crossP
   write (*,*) ' crossZ = ',crossZ
   write (*,*) ' ------------------ '
  end if
            else
!
!
!     ...At this stage, the ray is not crossing the axis and its situation is as follows:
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
                blockFaceMaxR = (rayR == rmaxBlock)
                blockFaceMinZ = (rayZ == zminBlock)
                blockFaceMaxZ = (rayZ == zmaxBlock)

                reflectP = .false.
                reflectR =     (blockFaceMaxR .and. blockReflectMaxR .and. velRgt0)
                reflectZ =     (blockFaceMinZ .and. blockReflectMinZ .and. velZlt0) &
                          .or. (blockFaceMaxZ .and. blockReflectMaxZ .and. velZgt0)

                rayCrossesBoundaryR = (.not.reflectR .and. crossR)
                rayCrossesBoundaryZ = (.not.reflectZ .and. crossZ)
                rayCrossesBoundaryP = (                    crossP)

     if (rayTag == tag) then
      write (*,*) ' reflectR  = ',reflectR
      write (*,*) ' reflectP  = ',reflectP
      write (*,*) ' reflectZ  = ',reflectZ
      write (*,*) ' rayCrossesBoundaryR = ',rayCrossesBoundaryR
      write (*,*) ' rayCrossesBoundaryP = ',rayCrossesBoundaryP
      write (*,*) ' rayCrossesBoundaryZ = ',rayCrossesBoundaryZ
     end if

                if (rayCrossesBoundaryR .or. rayCrossesBoundaryP .or. rayCrossesBoundaryZ) then

                    centerNeleOld = centerNele                          ! for cell (ip,jp,kp) at center *
                    gradNeleROld  = gradNeleR                           ! for cell (ip,jp,kp) at center *
                    gradNeleZOld  = gradNeleZ                           ! for cell (ip,jp,kp) at center *
                    gradNelePOld  = gradNeleP                           ! for cell (ip,jp,kp) at center *
                    distROld      = rayR - centerCellR                  ! for cell (ip,jp,kp) at position N
                    distZOld      = rayZ - centerCellZ                  ! for cell (ip,jp,kp) at position N
                    distPOld      = rayP - centerCellP                  ! for cell (ip,jp,kp) at position N
                    centerNeleNew = ed_cellNele     (  i,j,k)           ! for cell (i ,j ,k ) at center +
                    gradNeleRNew  = ed_cellGradNele (1,i,j,k)           ! for cell (i ,j ,k ) at center +
                    gradNeleZNew  = ed_cellGradNele (2,i,j,k)           ! for cell (i ,j ,k ) at center +
                    gradNelePNew  = ed_cellGradNele (3,i,j,k)           ! for cell (i ,j ,k ) at center +
                    distRNew      = rayR - ed_cellCenters (i,1)         ! for cell (i ,j ,k ) at position N
                    distZNew      = rayZ - ed_cellCenters (j,2)         ! for cell (i ,j ,k ) at position N
                    distPNew      = rayP - ed_cellCenters (k,3)         ! for cell (i ,j ,k ) at position N

                    NeleOld = centerNeleOld + gradNeleROld * distROld &
                                            + gradNeleZOld * distZOld &
                                            + gradNelePOld * distPOld

                    NeleNew = centerNeleNew + gradNeleRNew * distRNew &
                                            + gradNeleZNew * distZNew &
                                            + gradNelePNew * distPNew

                    if (NeleOld <= 0.0) then
                        call Driver_abortFlash ('[ed_traceBlockRays3DCyl] ERROR: NeleOld <= 0 for a cell (Snell)')
                    end if

                    if (NeleNew <= 0.0) then
                        call Driver_abortFlash ('[ed_traceBlockRays3DCyl] ERROR: NeleNew <= 0 for a cell (Snell)')
                    end if

                    if (rayCrossesBoundaryR) then
                        vNewSqr  = velR * velR + (NeleOld - NeleNew) * c2div1nc
                        reflectR = vNewSqr < 0.0
                        if (.not.reflectR) then
                             velR = sign (1.,velR) * sqrt (vNewSqr)
                        end if
                    end if

                    if (rayCrossesBoundaryZ) then
                        vNewSqr  = velZ * velZ + (NeleOld - NeleNew) * c2div1nc
                        reflectZ = vNewSqr < 0.0
                        if (.not.reflectZ) then
                             velZ = sign (1.,velZ) * sqrt (vNewSqr)
                        end if
                    end if

                    if (rayCrossesBoundaryP) then
                        vNewSqr  = velP * velP + (NeleOld - NeleNew) * c2div1nc
                        reflectP = vNewSqr < 0.0
                        if (.not.reflectP) then
                             velP = sign (1.,velP) * sqrt (vNewSqr)
                        end if
                    end if

                end if

                if (reflectR) then
                    i = ip
                    velR = - velR
                    crossR = .false.
                end if

                if (reflectZ) then
                    j = jp
                    velZ = - velZ
                    crossZ = .false.
                end if

                if (reflectP) then
                    k = kp
                    velP = - velP
                    crossP = .false.
                end if

                if (crossR) then
                    nudgeR = (i - ip) * cellWallThicknessRhalf
                end if

                if (crossZ) then
                    nudgeZ = (j - jp) * cellWallThicknessZhalf
                end if

                if (crossP) then
                    nudgeP = (k - kp) * cellWallThicknessPhalf
                end if

                rayR = rayR + nudgeR
                rayZ = rayZ + nudgeZ
                rayP = rayP + nudgeP

                newCell = crossR .or. crossZ .or. crossP

     if (rayTag == tag) then
      write (*,*) ' i,j,k (new)  = ',i,j,k
      write (*,*) ' rayR (nudge) = ',rayR
      write (*,*) ' rayP (nudge) = ',rayP
      write (*,*) ' rayZ (nudge) = ',rayZ
      write (*,*) ' velR         = ',velR
      write (*,*) ' velP         = ',velP
      write (*,*) ' velZ         = ',velZ
      write (*,*) ' newCell      = ',newCell
     end if

            end if     ! crossing axis condition
        end if         ! new cell condition
!
!
!     ...We are now sure about the target cell. Check, if the target cell (i,j,k) is still within the block.
!        If it is, and the target cell is a new cell, we have to calculate the new cell data together with
!        the new electron density and the new electron temperature where the ray is located in the target cell.
!        If the target cell is not within the block, we first have to make sure, that check if the ray
!        coordinates are still within the defined domain. If not, store its latest data and mark it as
!        nonexistent. If the ray is still within the domain boundaries, we must make sure that the angular
!        position corresponds to one within the proper limits of [0-2pi] befor exiting the current block loop.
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

                rminCell    = ed_cellEdges   (i  ,1)
                rmaxCell    = ed_cellEdges   (i+1,1)
                zminCell    = ed_cellEdges   (j  ,2)
                zmaxCell    = ed_cellEdges   (j+1,2)
                pminCell    = ed_cellEdges   (k  ,3)
                pmaxCell    = ed_cellEdges   (k+1,3)
                cellZbar    = ed_cellZbar    (i,j,k)
                cellDensity = ed_cellDensity (i,j,k)
                cellVolume  = ed_cellVolume  (i,j,k)
                cellMass    = cellDensity * cellVolume
                centerCellR = ed_cellCenters (i,1)
                centerCellZ = ed_cellCenters (j,2)
                centerCellP = ed_cellCenters (k,3)
                centerNele  = ed_cellNele     (  i,j,k)
                centerTele  = ed_cellTele     (  i,j,k)
                gradNeleR   = ed_cellGradNele (1,i,j,k)
                gradNeleZ   = ed_cellGradNele (2,i,j,k)
                gradNeleP   = ed_cellGradNele (3,i,j,k)
                gradTeleR   = ed_cellGradTele (1,i,j,k)
                gradTeleZ   = ed_cellGradTele (2,i,j,k)
                gradTeleP   = ed_cellGradTele (3,i,j,k)

                distR   = rayR - centerCellR
                distZ   = rayZ - centerCellZ
                distP   = rayP - centerCellP
                Nele    = centerNele  +  gradNeleR * distR  +  gradNeleZ * distZ  +  gradNeleP * distP
                Tele    = centerTele  +  gradTeleR * distR  +  gradTeleZ * distZ  +  gradTeleP * distP

                if (Nele <= 0.0) then
                    call Driver_abortFlash ('[ed_traceBlockRays3DCyl] ERROR: Nele <= 0 for a cell (target)')
                end if

                if (Tele <= 0.0) then
                    call Driver_abortFlash ('[ed_traceBlockRays3DCyl] ERROR: Tele <= 0 for a cell (target)')
                end if

            end if

        else

            ed_rays (RAY_POSX,ray) = rayR
            ed_rays (RAY_POSY,ray) = rayP
            ed_rays (RAY_POSZ,ray) = rayZ
            ed_rays (RAY_VELX,ray) = velR
            ed_rays (RAY_VELY,ray) = velP
            ed_rays (RAY_VELZ,ray) = velZ
            ed_rays (RAY_POWR,ray) = rayPower

            inDomain =      (rayR > ed_xminDomain) &  ! Note the absense of angular domain
                      .and. (rayR < ed_xmaxDomain)    ! check, as this is periodic boundary
            if (.not. domainPeriodicY) inDomain = (inDomain &
                                                   .and. (rayZ > ed_yminDomain) &
                                                   .and. (rayZ < ed_ymaxDomain))
  if (rayTag == tag) then
   write (*,*) ' ---- I am here 2 --- '
   write (*,*) ' inDomain = ',inDomain
   write (*,*) ' rayR = ',rayR
   write (*,*) ' rayP = ',rayP
   write (*,*) ' rayZ = ',rayZ
   write (*,*) ' velR = ',velR
   write (*,*) ' velP = ',velP
   write (*,*) ' velZ = ',velZ
   write (*,*) ' ------------------ '
  end if

            if (.not.inDomain) then
                 ed_rays (RAY_POSX,ray) = rayR - nudgeR             ! undo the nudging
                 ed_rays (RAY_POSY,ray) = rayP - nudgeP             ! since it is not
                 ed_rays (RAY_POSZ,ray) = rayZ - nudgeZ             ! needed anymore
                 ed_rays (RAY_BLCK,ray) = real (RAY_OUTDOMAIN)
                 ed_energyOutTimeStep   = ed_energyOutTimeStep + rayPower * timeStep
                 numDeadRays = numDeadRays + 1
            else
                 call ed_commHandleOffBlkRay(ray)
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
!     ...Check to see if we ran out of laser IO buffer space
!
!
     if(writeRay .and. (nRayWritePositions > ed_laserIOMaxNumberOfPositions) ) then
        print *, "[ed_traceBlockRays3DCyl] Ray ", ray, &
                 " ran out of IO buffer space (", nRayWritePositions, ")"
     end if
!
!
!     ...Consider next ray.
!
!
  end do
!$omp end do nowait

  if (numDeadRays > 0) then
      call ed_commIncrementDeadRays(numDeadRays)
  end if
!
!
!     ...Ready!
!
!
  return

contains

function RK2 (r,vr,p,vp,nr,np,dvrt,dvpt,t)
  implicit none
  real, intent (in) :: r,vr,p,vp,nr,np,dvrt,dvpt,t
  real :: r1, rinv, vr1, vp1, thalf
  real :: RK2 (1:4)
  thalf   = 0.5 * t
  rInv    = 1 / r
  r1      = r  + vr * thalf
  vr1     = vr + dvrt * thalf
  vp1     = vp + dvpt * thalf
  rinv    = 1 / r1
  RK2 (1) = r  + vr1 * t
  RK2 (2) = vr + (nr + rinv * vp1 * vp1) * t
  RK2 (3) = p  + vp1 * rinv * t
  RK2 (4) = vp + (np - vr1 * vp1) * rinv * t
  return
end function RK2

function RK2error (r,vr,p,vp,nr,np,dvrt,dvpt,t)
  implicit none
  real, intent (in) :: r,vr,p,vp,nr,np,dvrt,dvpt,t
  real :: r1,rh,rinv,vr1,vrh,ph,vp1,vph,th,tf
  real :: RK2error (1:4)
  th    = 0.5  * t
  tf    = 0.25 * t
  r1    = r  + vr * tf                         !
  vr1   = vr + dvrt * tf                       !
  vp1   = vp + dvpt * tf                       !
  rinv  = 1 / r1                               !
  rh    = r  + vr1 * th                        !
  vrh   = vr + (nr + rinv * vp1 * vp1) * th    !
  ph    = p  + vp1 * rinv * th                 !
  vph   = vp + (np - vr1 * vp1) * rinv * th    !
  rinv  = 1 / rh                               !  2 steps of t/2
  r1    = rh  + vrh * tf                       !
  vr1   = vrh + (nr + rinv * vph * vph) * tf   !
  vp1   = vph + (np - vrh * vph) * rinv * tf   !
  rinv  = 1 / r1                               !
  rh    = rh  + vr1 * th                       !
  vrh   = vrh + (nr + rinv * vp1 * vp1) * th   !
  ph    = ph  + vp1 * rinv * th                !
  vph   = vph + (np - vr1 * vp1) * rinv * th   !
  r1    = r  + vr * th                            !
  vr1   = vr + dvrt * th                          !  intermediates for 1 step of t
  vp1   = vp + dvpt * th                          !
  rinv  = 1 / r1                                  !
  RK2error (1) = abs (r + vr1 * t - rh)
  RK2error (2) = abs (vr + (nr + rinv * vp1 * vp1) * t - vrh)
  RK2error (3) = abs (p + vp1 * rinv * t - ph)
  RK2error (4) = abs (vp + (np - vr1 * vp1) * rinv * t - vph)
  return
end function RK2error


!function RK2error (r,vr,p,vp,nr,np,t)
!  implicit none
!  real, intent (in) :: r,vr,p,vp,nr,np,t
!  real :: rh,vrh,ph,vph,thalf
!  real :: RK2error (1:4)
!  thalf = 0.5 * t
!  RK2error = RK2 (r,vr,p,vp,nr,np,thalf)
!  rh  = RK2error (1)
!  vrh = RK2error (2)
!  ph  = RK2error (3)
!  vph = RK2error (4)
!  RK2error = abs (RK2 (r,vr,p,vp,nr,np,t) - RK2 (rh,vrh,ph,vph,nr,np,thalf))
!  return
!end function RK2error

subroutine dumpRayInfo ()
  implicit none
  write (*,*) ' rayTag                = ',rayTag
  write (*,*) ' rayBlock              = ',rayBlock
  write (*,*) ' rayR                  = ',rayR
  write (*,*) ' rayP                  = ',rayP
  write (*,*) ' rayZ                  = ',rayZ
  write (*,*) ' velR                  = ',velR
  write (*,*) ' velP                  = ',velP
  write (*,*) ' velZ                  = ',velZ
  return
end subroutine dumpRayInfo

subroutine dumpBlockInfo ()
  implicit none
  write (*,*) ' blockRmin             = ',rminBlock
  write (*,*) ' blockRmax             = ',rmaxBlock
  write (*,*) ' blockPmin             = ',pminBlock
  write (*,*) ' blockPmax             = ',pmaxBlock
  write (*,*) ' blockZmin             = ',zminBlock
  write (*,*) ' blockZmax             = ',zmaxBlock
  write (*,*) ' deltaR                = ',deltaR
  write (*,*) ' deltaP                = ',deltaP
  write (*,*) ' deltaZ                = ',deltaZ
  return
end subroutine dumpBlockInfo

subroutine dumpCellInfo ()
  implicit none
  write (*,*) ' cellStepErrorR         = ',cellStepErrorR
  write (*,*) ' cellStepErrorP         = ',cellStepErrorP
  write (*,*) ' cellWallThicknessRhalf = ',cellWallThicknessRhalf
  write (*,*) ' cellWallThicknessPhalf = ',cellWallThicknessPhalf
  write (*,*) ' cellWallThicknessZhalf = ',cellWallThicknessZhalf
  return
end subroutine dumpCellInfo

end subroutine ed_traceBlockRays3DCyl
