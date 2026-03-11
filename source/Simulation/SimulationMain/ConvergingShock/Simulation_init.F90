!!****if* source/Simulation/SimulationMain/ConvergingShock/Simulation_init
!!
!! NAME
!!  Simulation_init
!!
!! SYNOPSIS
!!  Simulation_init()
!!
!! DESCRIPTION
!!  Initializes data for the Converging Shock problem.
!!  A cylindrical shock wave in water (stiffened gas EOS)
!!  converging toward the center.
!!
!!***

subroutine Simulation_init()

  use Simulation_data
  use Driver_interface, ONLY : Driver_getMype
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none

#include "Flash.h"
#include "constants.h"

  call Driver_getMype(MESH_COMM, sim_meshMe)

  call RuntimeParameters_get('sim_pAmbient',   sim_pAmbient)
  call RuntimeParameters_get('sim_rhoAmbient', sim_rhoAmbient)
  call RuntimeParameters_get('sim_pShock',     sim_pShock)
  call RuntimeParameters_get('sim_rhoShock',   sim_rhoShock)
  call RuntimeParameters_get('sim_velShock',   sim_velShock)
  call RuntimeParameters_get('sim_rInit',      sim_rInit)
  call RuntimeParameters_get('sim_shockWidth', sim_shockWidth)
  call RuntimeParameters_get('sim_xctr',       sim_xCenter)
  call RuntimeParameters_get('sim_yctr',       sim_yCenter)
  call RuntimeParameters_get('sim_zctr',       sim_zCenter)
  call RuntimeParameters_get('gamma',          sim_gamma)
  call RuntimeParameters_get('eos_pInf',       sim_pInf)
  call RuntimeParameters_get('sim_nsubzones',  sim_nSubZones)
  call RuntimeParameters_get('smallx',         sim_smallX)
  call RuntimeParameters_get('smlrho',         sim_smallRho)
  call RuntimeParameters_get('smallp',         sim_smallP)
  call RuntimeParameters_get('smallT',         sim_smallT)

  sim_inSubZones = 1.0 / real(sim_nSubZones)
  sim_inszd      = sim_inSubZones**NDIM

  if (sim_meshMe == MASTER_PE) then
     print *, '============================================='
     print *, ' Converging Shock in Water (Stiffened Gas)'
     print *, '============================================='
     print *, ' gamma       =', sim_gamma
     print *, ' p_inf       =', sim_pInf, ' dyn/cm^2'
     print *, ' rho_ambient =', sim_rhoAmbient, ' g/cm^3'
     print *, ' P_ambient   =', sim_pAmbient, ' dyn/cm^2'
     print *, ' P_shock     =', sim_pShock, ' dyn/cm^2'
     print *, ' rho_shock   =', sim_rhoShock, ' g/cm^3'
     print *, ' vel_shock   =', sim_velShock, ' cm/s'
     print *, ' r_init      =', sim_rInit, ' cm'
     print *, ' shock_width =', sim_shockWidth, ' cm'
     print *, ' center      = (', sim_xCenter, ',', sim_yCenter, ')'
     print *, '============================================='
  end if

  return
end subroutine Simulation_init
