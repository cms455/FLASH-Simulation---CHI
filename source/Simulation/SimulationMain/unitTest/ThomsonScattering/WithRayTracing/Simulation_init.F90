!!****if* source/Simulation/SimulationMain/unitTest/ThomsonScattering/WithRayTracing/Simulation_init
!!
!! NAME
!!
!!  Simulation_init
!!
!! SYNOPSIS
!!
!!  Simulation_init ()
!!
!! DESCRIPTION
!!
!!  Initializes all the data specified in Simulation_data, for the Thomson scattering
!!  unit test.
!!
!!***

subroutine Simulation_init()

  use Simulation_data

  use Grid_interface,              ONLY : Grid_getGeometry

  use Driver_interface,            ONLY : Driver_abortFlash, &
                                          Driver_getComm,    &
                                          Driver_getMype

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none

#include "constants.h"
#include "Flash.h"

  integer :: geometry
  integer :: lrefineMin, lrefineMax

  real    :: tcross
!
!
!     ...Get the needed data.
!
!
  call Driver_getMype        (GLOBAL_COMM,                  sim_globalMe           )
  call Driver_getComm        (GLOBAL_COMM,                  sim_globalComm         )

  call RuntimeParameters_get ("lrefine_min",                lrefineMin             )
  call RuntimeParameters_get ("lrefine_max",                lrefineMax             )
  call RuntimeParameters_get ("basenm",                     sim_baseName           )
  call RuntimeParameters_get ("sim_densitySUR",             sim_densitySUR         )
  call RuntimeParameters_get ("sim_densityTSM",             sim_densityTSM         )
  call RuntimeParameters_get ("sim_printBlockVariables",    sim_printBlockVariables)
  call RuntimeParameters_get ("sim_sphereTSMcenterX",       sim_sphereTSMcenterX   )
  call RuntimeParameters_get ("sim_sphereTSMcenterY",       sim_sphereTSMcenterY   )
  call RuntimeParameters_get ("sim_sphereTSMcenterZ",       sim_sphereTSMcenterZ   )
  call RuntimeParameters_get ("sim_sphereTSMradius",        sim_sphereTSMradius    )
  call RuntimeParameters_get ("sim_tempSURelectrons",       sim_tempSURelectrons   )
  call RuntimeParameters_get ("sim_tempSURions",            sim_tempSURions        )
  call RuntimeParameters_get ("sim_tempTSMelectrons",       sim_tempTSMelectrons   )
  call RuntimeParameters_get ("sim_tempTSMions",            sim_tempTSMions        )
  call RuntimeParameters_get ("sim_velXSUR",                sim_velXSUR            )
  call RuntimeParameters_get ("sim_velYSUR",                sim_velYSUR            )
  call RuntimeParameters_get ("sim_velZSUR",                sim_velZSUR            )
  call RuntimeParameters_get ("sim_velXTSM",                sim_velXTSM            )
  call RuntimeParameters_get ("sim_velYTSM",                sim_velYTSM            )
  call RuntimeParameters_get ("sim_velZTSM",                sim_velZTSM            )
  call RuntimeParameters_get ("xmax",                       sim_domainXmax         )
  call RuntimeParameters_get ("ymax",                       sim_domainYmax         )
  call RuntimeParameters_get ("zmax",                       sim_domainZmax         )
  call RuntimeParameters_get ("xmin",                       sim_domainXmin         )
  call RuntimeParameters_get ("ymin",                       sim_domainYmin         )
  call RuntimeParameters_get ("zmin",                       sim_domainZmin         )

  if (lrefineMin /= lrefineMax) then
      call Driver_abortFlash ('[Simulation_init] ERROR: lrefine_min must match lrefine_max')
  end if

  sim_refinementLevel = lrefineMax

  call Grid_getGeometry (geometry)

  if ((NDIM /= 3) .or. (geometry /= CARTESIAN)  ) then
      call Driver_abortFlash ('Simulation_init: Only 3D cartesian geometry allowed!')
  endif

  if (sim_densitySUR <= 0.0) then
      call Driver_abortFlash ('Simulation_init: Density of surrounding material <= 0!')
  endif

  if (sim_densityTSM <= 0.0) then
      call Driver_abortFlash ('Simulation_init: Density of scattering material <= 0!')
  endif

  if (sim_sphereTSMradius <= 0.0) then
      call Driver_abortFlash ('Simulation_init: Radius of scattering material sphere <= 0!')
  endif

  if (sim_tempSURelectrons <= 0.0) then
      call Driver_abortFlash ('Simulation_init: Electron temperature of surrounding material <= 0!')
  endif

  if (sim_tempTSMelectrons <= 0.0) then
      call Driver_abortFlash ('Simulation_init: Electron temperature of scattering material <= 0!')
  endif

  if (sim_tempSURions <= 0.0) then
      call Driver_abortFlash ('Simulation_init: Ion temperature of surrounding material <= 0!')
  endif

  if (sim_tempTSMions <= 0.0) then
      call Driver_abortFlash ('Simulation_init: Ion temperature of scattering material <= 0!')
  endif

  if (sim_tempTSMions /= sim_tempTSMelectrons) then
      call Driver_abortFlash ('Simulation_init: Ion/ele temperature of scattering material not equal!')
  endif

  if (sim_tempTSMelectrons < 1.e+1) then
      call Driver_abortFlash ('Simulation_init: Ion/ele Al temperature must be >= 10 eV!')
  endif

  if (sim_tempTSMelectrons > 1.e+3) then
      call Driver_abortFlash ('Simulation_init: Ion/ele Al temperature must be <= 1000 eV!')
  endif
!
!
!     ...Convert the input eV temperatures to Kelvin.
!
!
  sim_tempSURelectrons = sim_tempSURelectrons * sim_eV2Kelvin
  sim_tempTSMelectrons = sim_tempTSMelectrons * sim_eV2Kelvin
  sim_tempSURions      = sim_tempSURions      * sim_eV2Kelvin
  sim_tempTSMions      = sim_tempTSMions      * sim_eV2Kelvin

  return
end subroutine Simulation_init
