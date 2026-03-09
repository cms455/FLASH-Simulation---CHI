!!****if* source/Simulation/SimulationMain/unitTest/XrayImaging/PureSphere/Simulation_init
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
!!  Initializes all the data specified in Simulation_data for the X-ray imaging
!!  unit test.
!!
!!***

subroutine Simulation_init()

  use Simulation_data

  use Grid_interface,              ONLY : Grid_getGeometry

  use Driver_interface,            ONLY : Driver_abortFlash,  &
                                          Driver_getComm,     &
                                          Driver_getMype,     &
                                          Driver_getNumProcs

  use PhysicalConstants_interface, ONLY : PhysicalConstants_get

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none

#include "constants.h"
#include "Flash.h"

  integer :: geometry
  integer :: lrefineMin, lrefineMax
!
!
!     ...Get the needed data.
!
!
  call Driver_getComm        (GLOBAL_COMM,                    sim_globalComm              )
  call Driver_getMype        (GLOBAL_COMM,                    sim_globalMe                )
  call Driver_getNumProcs    (GLOBAL_COMM,                    sim_globalNumProcs          )

  call RuntimeParameters_get ("lrefine_min",                  lrefineMin                  )
  call RuntimeParameters_get ("lrefine_max",                  lrefineMax                  )
  call RuntimeParameters_get ("basenm",                       sim_baseName                )
  call RuntimeParameters_get ("sim_densityDomain",            sim_densityDomain           )
  call RuntimeParameters_get ("sim_densitySphere",            sim_densitySphere           )
  call RuntimeParameters_get ("sim_printBlockVariables",      sim_printBlockVariables     )
  call RuntimeParameters_get ("sim_sphereRadius",             sim_sphereRadius            )
  call RuntimeParameters_get ("xmax",                         sim_domainXmax              )
  call RuntimeParameters_get ("xmin",                         sim_domainXmin              )
  call RuntimeParameters_get ("ymax",                         sim_domainYmax              )
  call RuntimeParameters_get ("ymin",                         sim_domainYmin              )
  call RuntimeParameters_get ("zmax",                         sim_domainZmax              )
  call RuntimeParameters_get ("zmin",                         sim_domainZmin              )
!
!
!       ...Catch bad data.
!
!
  if (lrefineMin /= lrefineMax) then
      call Driver_abortFlash ('[Simulation_init] ERROR: lrefine_min must match lrefine_max')
  end if

  if (sim_densityDomain < 0.0) then
      call Driver_abortFlash ('[Simulation_init] ERROR: Negative domain density!')
  end if

  if (sim_densitySphere < 0.0) then
      call Driver_abortFlash ('[Simulation_init] ERROR: Negative sphere density!')
  end if

  if (sim_sphereRadius <= 0.0) then
      call Driver_abortFlash ('[Simulation_init] ERROR: No Sphere radius specified!')
  end if

  call Grid_getGeometry (geometry)

  if ((NDIM /= 3) .or. (geometry /= CARTESIAN)  ) then
      call Driver_abortFlash ('[Simulation_init] ERROR: geometry must be 3D cartesian for X-ray imaging!')
  endif
!
!
!       ...Do some needed chores.
!
!
  sim_baseName = adjustl (sim_baseName)    ! to get ready to use 'trim'

  sim_centerX = 0.5 * (sim_domainXmax + sim_domainXmin)
  sim_centerY = 0.5 * (sim_domainYmax + sim_domainYmin)
  sim_centerZ = 0.5 * (sim_domainZmax + sim_domainZmin)
!
!
!     ...Ready!
!
!
  return
end subroutine Simulation_init
