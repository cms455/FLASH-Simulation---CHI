!!****if* source/physics/sourceTerms/EnergyDeposition/localAPI/ed_traceBlockRays3DCyl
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
!!                    i -> radial part
!!                    j -> z-direction part
!!                    k -> angular part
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

  implicit none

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

  cellEnergyDepot (iminBlock:imaxBlock,jminBlock:jmaxBlock,kminBlock:kmaxBlock) = 0.0

  if (present(cellIntensityDepot)) then
       cellIntensityDepot (iminBlock: ,jminBlock: ,kminBlock: ) = 0.0
  end if

  return
end subroutine ed_traceBlockRays3DCyl
