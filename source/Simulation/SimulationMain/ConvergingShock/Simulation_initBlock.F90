!!****if* source/Simulation/SimulationMain/ConvergingShock/Simulation_initBlock
!!
!! NAME
!!  Simulation_initBlock
!!
!! SYNOPSIS
!!  call Simulation_initBlock(integer(IN) :: blockId)
!!
!! DESCRIPTION
!!  Initializes fluid data for a specified block.
!!  Sets up a converging cylindrical shock wave in water.
!!
!!  The initial condition is an annular shell of shocked material
!!  (high pressure, compressed density, inward velocity) surrounded
!!  by ambient water at rest.
!!
!! ARGUMENTS
!!  blockId - the block to initialize
!!
!!***

!!REORDER(4): solnData

subroutine Simulation_initBlock(blockId)

  use Simulation_data, ONLY: sim_pAmbient, sim_rhoAmbient, &
       sim_pShock, sim_rhoShock, sim_velShock, &
       sim_rInit, sim_shockWidth, &
       sim_xCenter, sim_yCenter, sim_zCenter, &
       sim_gamma, sim_pInf, &
       sim_smallX, sim_smallRho, sim_smallP, sim_smallT, &
       sim_nSubZones, sim_inSubZones, sim_inszd

  use Grid_interface, ONLY : Grid_getBlkIndexLimits, Grid_getBlkPtr, &
       Grid_releaseBlkPtr, Grid_getCellCoords

  implicit none

#include "constants.h"
#include "Flash.h"

  integer, intent(IN) :: blockId

  integer :: i, j, k, ii, jj
  real    :: xx, yy, zz, dxx, dyy
  real    :: xDist, yDist, dist, distInv
  real    :: rInner, rOuter
  real    :: rho, p, eint, ener, vx, vy, vz, gamc, game
  real    :: gammam1_inv
  real    :: gaussArg, gaussFrac, sigma

  real, allocatable, dimension(:) :: xCoord, yCoord, zCoord
  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  integer :: sizeX, sizeY, sizeZ
  real, dimension(:,:,:,:), pointer :: solnData

  logical :: gcell = .true.

  ! Precompute
  gammam1_inv = 1.0 / (sim_gamma - 1.0)
  rInner = sim_rInit - 0.5 * sim_shockWidth
  rOuter = sim_rInit + 0.5 * sim_shockWidth
  sigma  = sim_shockWidth / 2.355  ! FWHM = shockWidth, so sigma = FWHM/2.355

  call Grid_getBlkIndexLimits(blockId, blkLimits, blkLimitsGC)

  sizeX = blkLimitsGC(HIGH,IAXIS) - blkLimitsGC(LOW,IAXIS) + 1
  allocate(xCoord(sizeX)); xCoord = 0.0
  sizeY = blkLimitsGC(HIGH,JAXIS) - blkLimitsGC(LOW,JAXIS) + 1
  allocate(yCoord(sizeY)); yCoord = 0.0
  sizeZ = blkLimitsGC(HIGH,KAXIS) - blkLimitsGC(LOW,KAXIS) + 1
  allocate(zCoord(sizeZ)); zCoord = 0.0

  call Grid_getCellCoords(IAXIS, blockId, CENTER, gcell, xCoord, sizeX)
  if (NDIM >= 2) call Grid_getCellCoords(JAXIS, blockId, CENTER, gcell, yCoord, sizeY)
  if (NDIM == 3) call Grid_getCellCoords(KAXIS, blockId, CENTER, gcell, zCoord, sizeZ)

  call Grid_getBlkPtr(blockId, solnData)

  do k = blkLimitsGC(LOW,KAXIS), blkLimitsGC(HIGH,KAXIS)
     zz = zCoord(k)

     do j = blkLimitsGC(LOW,JAXIS), blkLimitsGC(HIGH,JAXIS)
        yy = yCoord(j)

        do i = blkLimitsGC(LOW,IAXIS), blkLimitsGC(HIGH,IAXIS)
           xx = xCoord(i)

           ! Distance from center
           xDist = xx - sim_xCenter
           yDist = (yy - sim_yCenter) * K2D
           dist  = sqrt(xDist**2 + yDist**2)

           ! Gaussian shock profile centered at r = sim_rInit
           gaussArg = -0.5 * ((dist - sim_rInit) / sigma)**2
           if (gaussArg > -20.0) then
              gaussFrac = exp(gaussArg)
           else
              gaussFrac = 0.0
           end if

           ! Smooth interpolation between ambient and shocked states
           rho  = sim_rhoAmbient + (sim_rhoShock - sim_rhoAmbient) * gaussFrac
           p    = sim_pAmbient   + (sim_pShock   - sim_pAmbient)   * gaussFrac
           eint = (p + sim_gamma * sim_pInf) * gammam1_inv / rho

           ! Inward radial velocity (also Gaussian-weighted)
           distInv = 1.0 / max(dist, 1.0e-30)
           vx = -sim_velShock * gaussFrac * xDist * distInv
           vy = -sim_velShock * gaussFrac * yDist * distInv
           vz = 0.0

           ! Total energy = internal + kinetic
           ener = eint + 0.5 * (vx**2 + vy**2 + vz**2)

           ! Sound speed gamma: keep gamc = gamma (standard).
           ! The stiffened gas sound speed correction c^2 = gamma*(P+pInf)/rho
           ! is handled directly in the hydro eigenvalue computation.
           gamc = sim_gamma

           ! Energy gamma: game = P/(rho*eint) + 1
           game = p / (rho * eint) + 1.0

           ! Store values
           solnData(DENS_VAR,i,j,k) = rho
           solnData(PRES_VAR,i,j,k) = p
           solnData(EINT_VAR,i,j,k) = eint
           solnData(ENER_VAR,i,j,k) = ener
           solnData(GAMC_VAR,i,j,k) = gamc
           solnData(GAME_VAR,i,j,k) = game
           solnData(VELX_VAR,i,j,k) = vx
           solnData(VELY_VAR,i,j,k) = vy
           solnData(VELZ_VAR,i,j,k) = vz
           solnData(TEMP_VAR,i,j,k) = eint * sim_smallT  ! placeholder; EOS will compute

           if (NSPECIES > 0) then
              solnData(SPECIES_BEGIN,i,j,k) = 1.0 - (NSPECIES-1)*sim_smallX
              solnData(SPECIES_BEGIN+1:SPECIES_END,i,j,k) = sim_smallX
           end if

        enddo
     enddo
  enddo

  call Grid_releaseBlkPtr(blockId, solnData)

  deallocate(xCoord)
  deallocate(yCoord)
  deallocate(zCoord)

  return
end subroutine Simulation_initBlock
