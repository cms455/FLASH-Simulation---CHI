!!****if* source/Simulation/SimulationMain/ConvergingShock/Simulation_adjustEvolution
!!
!! NAME
!!  Simulation_adjustEvolution
!!
!! SYNOPSIS
!!  call Simulation_adjustEvolution(integer(IN) :: blkcnt,
!!                                  integer(IN) :: blklst(blkcnt),
!!                                  integer(IN) :: nstep,
!!                                  real(IN)    :: dt,
!!                                  real(IN)    :: stime)
!!
!! DESCRIPTION
!!  Single-pulse laser ring energy deposition with 5% spatial noise:
!!  Pulse: 0.05 mJ at r = 150 um, peak at t = 500 ps
!!  Gaussian spatial (FWHM = 5 um) and temporal (FWHM = 500 ps)
!!
!!***

subroutine Simulation_adjustEvolution(blkcnt, blklst, nstep, dt, stime)

  use Simulation_data, ONLY: sim_rInit, sim_shockWidth, sim_gamma, sim_pInf, &
       sim_xCenter, sim_yCenter

  use Grid_interface, ONLY : Grid_getBlkIndexLimits, Grid_getBlkPtr, &
       Grid_releaseBlkPtr, Grid_getCellCoords

  use Eos_interface, ONLY : Eos_wrapped

  implicit none

#include "constants.h"
#include "Flash.h"

  integer, intent(IN) :: blkcnt
  integer, intent(IN) :: blklst(blkcnt)
  integer, intent(IN) :: nstep
  real,    intent(IN) :: dt
  real,    intent(IN) :: stime

  !! ---- Pulse parameters ----
  real, parameter :: E_total  = 5.0e2            ! 0.05 mJ in erg
  real, parameter :: r_ring   = 1.5e-2           ! 150 um radius (cm)
  real, parameter :: t_peak   = 5.0e-10          ! Peak at 500 ps
  real, parameter :: FWHM_r   = 5.0e-4           ! 5 um FWHM (cm)
  real, parameter :: FWHM_t   = 5.0e-10          ! 500 ps temporal FWHM (s)
  real, parameter :: z_thick  = 3.0e-3           ! Water layer thickness (cm)
  real, parameter :: MY_PI    = 3.14159265358979323846
  real, parameter :: noise_amp = 0.05            ! 5% noise amplitude

  real :: sigma_r, sigma_t
  real :: Q0
  real :: gauss_t, gauss_r
  real :: dist
  real :: dE_spec
  real :: noise, hash_val
  logical :: pulse_active

  integer :: lb, blockID, i, j, k
  integer, dimension(2,MDIM) :: blkLimits, blkLimitsGC
  real, pointer, dimension(:,:,:,:) :: solnData
  integer :: sizeX, sizeY
  real, allocatable, dimension(:) :: xCoord, yCoord
  logical :: gcell = .true.

  !! Compute Gaussian widths
  sigma_r = FWHM_r / 2.355
  sigma_t = FWHM_t / 2.355

  !! Check if pulse is active
  pulse_active = (abs(stime - t_peak) <= 5.0 * sigma_t)

  !! Early exit if pulse not active
  if (.not. pulse_active) return

  !! Temporal Gaussian
  gauss_t = exp(-0.5 * ((stime - t_peak) / sigma_t)**2)

  !! Normalization
  Q0 = E_total / (2.0 * MY_PI * r_ring * sigma_r * sqrt(2.0*MY_PI) &
       * z_thick * sigma_t * sqrt(2.0*MY_PI))

  !! Loop over leaf blocks
  do lb = 1, blkcnt
     blockID = blklst(lb)

     call Grid_getBlkIndexLimits(blockID, blkLimits, blkLimitsGC)

     sizeX = blkLimitsGC(HIGH,IAXIS) - blkLimitsGC(LOW,IAXIS) + 1
     sizeY = blkLimitsGC(HIGH,JAXIS) - blkLimitsGC(LOW,JAXIS) + 1
     allocate(xCoord(sizeX)); xCoord = 0.0
     allocate(yCoord(sizeY)); yCoord = 0.0

     call Grid_getCellCoords(IAXIS, blockID, CENTER, gcell, xCoord, sizeX)
     call Grid_getCellCoords(JAXIS, blockID, CENTER, gcell, yCoord, sizeY)

     call Grid_getBlkPtr(blockID, solnData)

     do k = blkLimits(LOW,KAXIS), blkLimits(HIGH,KAXIS)
        do j = blkLimits(LOW,JAXIS), blkLimits(HIGH,JAXIS)
           do i = blkLimits(LOW,IAXIS), blkLimits(HIGH,IAXIS)

              dist = sqrt((xCoord(i) - sim_xCenter)**2 + &
                          (yCoord(j) - sim_yCenter)**2)

              !! Deterministic spatial noise from cell coordinates
              !! Hash function: fract(sin(dot(pos, vec)) * large_prime)
              hash_val = sin(12.9898d0 * xCoord(i) + 78.233d0 * yCoord(j))
              hash_val = hash_val * 43758.5453d0
              noise = noise_amp * (2.0 * (hash_val - floor(hash_val)) - 1.0)

              gauss_r = exp(-0.5 * ((dist - r_ring) / sigma_r)**2)
              dE_spec = Q0 * gauss_r * (1.0 + noise) * gauss_t * dt &
                   / solnData(DENS_VAR,i,j,k)

              if (dE_spec > 0.0) then
                 solnData(EINT_VAR,i,j,k) = solnData(EINT_VAR,i,j,k) + dE_spec
                 solnData(ENER_VAR,i,j,k) = solnData(ENER_VAR,i,j,k) + dE_spec
              endif

           enddo
        enddo
     enddo

     call Eos_wrapped(MODE_DENS_EI, blkLimits, blockID)

     call Grid_releaseBlkPtr(blockID, solnData)

     deallocate(xCoord)
     deallocate(yCoord)

  end do

  return
end subroutine Simulation_adjustEvolution
