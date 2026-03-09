!!****if* source/Simulation/SimulationMain/radflaHD/BondiAccretion/Simulation_init
!!
!! NAME
!!
!!  Simulation_init
!!
!!
!! SYNOPSIS
!!
!!  Simulation_init()
!!
!! DESCRIPTION
!!
!!  Initializes all the data specified in Simulation_data.
!!  It calls RuntimeParameters_get rotuine for initialization.
!!  Initializes initial conditions for Sedov Spherical Explosion 
!!  problem.
!!
!! ARGUMENTS
!!
!!   
!!
!! PARAMETERS
!!
!!  exp_energy      Explosion energy (distributed over 2^dimen central zones)
!!  t_init          Initial time since explosion
!!  sim_nsubzones      Number of `sub-zones' in cells for applying 1d profile
!!
!!***
subroutine Simulation_init()
  use Simulation_data
  use Simulation_interface, ONLY : Simulation_mapIntToStr
  use Driver_interface, ONLY : Driver_abortFlash, Driver_getMype
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get
  use Logfile_interface, ONLY : Logfile_stampMessage
  use Grid_interface, ONLY : Grid_getGeometry
  use Eos_interface
  use PhysicalConstants_interface

  implicit none

#include "constants.h"
#include "Flash.h"

  integer :: i
  integer :: geom

  integer, parameter :: max_stored_vars = 30
  real var_temp(max_stored_vars)

  logical :: dr_restart

  character (len=256) :: current_line

  integer :: j, ipos, NUNK_VARS_stored
!  integer :: var_key(max_stored_vars)
  integer :: var_key (NUNK_VARS)
  character (len=4) :: var_labels(max_stored_vars)

  real :: eddiFract, GM, gravConst

  call Driver_getMype(MESH_COMM, sim_meshMe)

  call Grid_getGeometry(geom)

  call RuntimeParameters_get( 'model_file',   model_file)
  call RuntimeParameters_get( 'smlrho',   sim_smlrho)
  call RuntimeParameters_get( 'smallt',   sim_smallt)
  call RuntimeParameters_get( 'smallx',   sim_smallx)
  call RuntimeParameters_get( 'smallP',   sim_smallP)
  call Eos_getParameters    ( smallE2=sim_smallEele)
  call RuntimeParameters_get( 'nsub', nsub)
  call RuntimeParameters_get( 'restart', sim_restart)
  call RuntimeParameters_get( 'ener_exp', sim_expEner)

  call RuntimeParameters_get( 'point_mass', sim_pointMass)
  call RuntimeParameters_get( 'rt_useMGD', sim_useMGD)

  call RuntimeParameters_get( 'hole_radius', sim_holeRadius)

  call RuntimeParameters_get( 'hole_radius', sim_holeRad)

  call RuntimeParameters_get("shellcond",sim_shellcond)
  call RuntimeParameters_get("paircond",sim_paircond)

  call RuntimeParameters_get("staticGpot", sim_staticGpot)
  call RuntimeParameters_get("shelldens", sim_shelldens)
  call RuntimeParameters_get("shelltempfac",sim_shelltempfac)
  call RuntimeParameters_get("rinner",sim_rinner)
  call RuntimeParameters_get("router",sim_router)
  call RuntimeParameters_get("bombRad",sim_bombRad)
  call RuntimeParameters_get("bombRadIn",sim_bombRadIn)
  call RuntimeParameters_get("ExpEner",sim_ExpEner)
  call RuntimeParameters_get("coremass",sim_coremass)
  call RuntimeParameters_get("gamma",sim_gamma) ! use for "ion" part of matter Eos 
  call RuntimeParameters_get("sim_TradInitScaleFactor",sim_TradInitScaleFactor)
  call RuntimeParameters_get("sim_initializeAnalytic",sim_initializeAnalytic)
  call RuntimeParameters_get("sim_accretionRate",sim_accretionRate)
  call RuntimeParameters_get("sim_plotScaledPressures",sim_plotScaledPressures)
  call RuntimeParameters_get("sim_tele",sim_tele)
  call RuntimeParameters_get("sim_tion",sim_tion)
  call RuntimeParameters_get("sim_trad",sim_trad)

  call RuntimeParameters_get("t_s",sim_t_s)
  call RuntimeParameters_get("t_vac",sim_t_vac)
  call RuntimeParameters_get("rho_s",sim_rho_s)
  call RuntimeParameters_get("rho_vac",sim_rho_vac)
  call RuntimeParameters_get("r_s",sim_r_s)
  call RuntimeParameters_get("rt_s",sim_rt_s)

  call RuntimeParameters_get("ptmass",sim_usedPointMass)
  call RuntimeParameters_get("op_transConst",sim_transOpacConst)

  ! Store physical constants:
  call PhysicalConstants_get("Stefan-Boltzmann",sim_sb)
  call PhysicalConstants_get("speed of light",sim_speedlt)
  sim_speedlt3 = sim_speedlt / 3.0
  call PhysicalConstants_get("Stefan-Boltzmann",sim_radconst)
  sim_radconst = 4.0 * sim_radconst / sim_speedlt

  call PhysicalConstants_get("Newton",gravConst)


  sim_massLoss = sim_massLoss * 2.0e33 / 31556926.

  ! Compute Bondi radius once and for all for this simulation,
  ! taking account of the mass of the central gravitating object
  ! as well as the expected (analytical) radiation pressure.

  GM = gravConst * sim_usedPointMass
  sim_luminosity = 1.6e5 * 3.99e33

  ! Fraction of Eddington luminosity with which the point mass is
  ! radiating, according to Krumholz et al.
  if (sim_useMGD) then
     eddiFract = sim_transOpacConst * sim_luminosity / (4.*PI*GM*sim_speedlt)
  else
     eddiFract = 0.0
  end if

  sim_soundSpeedInf = 1.3e7
  sim_bondiRadius = (1.0-eddiFract) * GM / (sim_soundSpeedInf**2)

  if (sim_meshME==MASTER_PE) then
     print*,' *** f_Eddi      :', eddiFract,      ' ***'
     print*,' *** Bondi Radius:', sim_bondiRadius,' ***'
  end if


  do i = UNK_VARS_BEGIN, UNK_VARS_END
     call Simulation_mapIntToStr(i, unklabels(i), MAPBLOCK_UNK)
     call makeLowercase(unklabels(i))
  enddo

end subroutine Simulation_init
