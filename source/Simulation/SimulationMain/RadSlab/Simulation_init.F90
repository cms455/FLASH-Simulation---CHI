!!****if* source/Simulation/SimulationMain/RadSlab/Simulation_init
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
!!
!! DESCRIPTION
!!
!!  Initializes all the parameters needed for a particular simulation
!!
!!
!! ARGUMENTS
!!
!!  
!!
!! PARAMETERS
!!
!!***

subroutine Simulation_init()
  use Simulation_data
  use RuntimeParameters_interface, ONLY : RuntimeParameters_get, RuntimeParameters_mapStrToInt
  use Logfile_interface, ONLY : Logfile_stamp
  
  implicit none

#include "constants.h"
#include "Flash.h"

  character(len=MAX_STRING_LENGTH) :: xl_bcString,xr_bcString
  character(len=MAX_STRING_LENGTH) :: yl_bcString,yr_bcString
  character(len=MAX_STRING_LENGTH) :: zl_bcString,zr_bcString

  call RuntimeParameters_get('sim_targetRadius', sim_targetRadius)
  call RuntimeParameters_get('sim_targetHeight', sim_targetHeight)
  call RuntimeParameters_get('sim_vacuumHeight', sim_vacuumHeight)
  
  call RuntimeParameters_get('sim_rhoTarg', sim_rhoTarg)
  call RuntimeParameters_get('sim_teleTarg', sim_teleTarg)
  call RuntimeParameters_get('sim_tionTarg', sim_tionTarg)
  call RuntimeParameters_get('sim_tradTarg', sim_tradTarg)

  call RuntimeParameters_get('sim_rhoCham', sim_rhoCham)
  call RuntimeParameters_get('sim_teleCham', sim_teleCham)
  call RuntimeParameters_get('sim_tionCham', sim_tionCham)
  call RuntimeParameters_get('sim_tradCham', sim_tradCham)

  !! Radiation source runtime parameters:
  call RuntimeParameters_get('sim_radSourceType', sim_radSourceType)
  call RuntimeParameters_get('sim_radSourceTMax', sim_radSourceTMax)
  call RuntimeParameters_get('sim_radSourceTMin', sim_radSourceTMin)
  call RuntimeParameters_get('sim_radSourceStart', sim_radSourceStart)
  call RuntimeParameters_get('sim_radSourceStop', sim_radSourceStop)
  call RuntimeParameters_get('sim_radSourcePeak', sim_radSourcePeak)
  call RuntimeParameters_get('sim_radSourceFWHM', sim_radSourceFWHM)

  !! Radiation source local data:
  call RuntimeParameters_get('rt_mgdNumGroups', sim_nGroups)

  call RuntimeParameters_get("rt_mgdXlBoundaryType", xl_bcString)
  call RuntimeParameters_get("rt_mgdXrBoundaryType", xr_bcString)
  call RuntimeParameters_get("rt_mgdYlBoundaryType", yl_bcString)
  call RuntimeParameters_get("rt_mgdYrBoundaryType", yr_bcString)
  call RuntimeParameters_get("rt_mgdZlBoundaryType", zl_bcString)
  call RuntimeParameters_get("rt_mgdZrBoundaryType", zr_bcString)
  call RuntimeParameters_mapStrToInt(xl_bcString,sim_mgdDomainBC(1))
  call RuntimeParameters_mapStrToInt(xr_bcString,sim_mgdDomainBC(2))
  call RuntimeParameters_mapStrToInt(yl_bcString,sim_mgdDomainBC(3))
  call RuntimeParameters_mapStrToInt(yr_bcString,sim_mgdDomainBC(4))
  call RuntimeParameters_mapStrToInt(zl_bcString,sim_mgdDomainBC(5))
  call RuntimeParameters_mapStrToInt(zr_bcString,sim_mgdDomainBC(6))


  !! Other local data:
  call RuntimeParameters_get('smallX', sim_smallX)

  call RuntimeParameters_get('sim_initGeom', sim_initGeom)

#ifdef FLASH_USM_MHD
  call RuntimeParameters_get('killdivb', sim_killdivb)
#endif
end subroutine Simulation_init
