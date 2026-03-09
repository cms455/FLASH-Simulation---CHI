!!****if* source/diagnostics/ThomsonScattering/localAPI/WithRayTracing/thsc_traceBlockRays3DRec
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

  implicit none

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

  cellRayCount  (:,:,:,:) = 0
  cellEnergyDepot (:,:,:) = 0.0

  return
end subroutine thsc_traceBlockRays3DRec
