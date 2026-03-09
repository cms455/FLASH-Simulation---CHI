!!****if* source/Simulation/SimulationMain/unitTest/Laser_RingOn3DCylCan/RadAcc/Simulation_init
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
!!  Initializes all the data specified in Simulation_data, for the laser ring on a 3D
!!  cylindrical can unit test.
!!
!!***

subroutine Simulation_init()

  use Simulation_data

  use Grid_interface,              ONLY : Grid_getGeometry

  use EnergyDeposition_data,       ONLY : ed_Boltzmann,      &
                                          ed_electronCharge, &
                                          ed_electronMass,   &
                                          ed_speedOfLight

  use Driver_interface,            ONLY : Driver_abortFlash,  &
                                          Driver_getComm,     &
                                          Driver_getMype,     &
                                          Driver_getNumProcs

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  use ed_interface,                ONLY : ed_inverseBremsstrahlungRate

  use ed_extractBeamsData,         ONLY : ed_extractBeamData

  implicit none

#include "constants.h"
#include "Flash.h"

  integer :: geometry
  integer :: lrefineMin, lrefineMax

  real    :: integral
  real    :: lnLambda
  real    :: ratio
  real    :: tcross
!
!
!     ...Get the needed data.
!
!
  call Driver_getComm        (GLOBAL_COMM,                  sim_globalComm         )
  call Driver_getMype        (GLOBAL_COMM,                  sim_globalMe           )
  call Driver_getNumProcs    (GLOBAL_COMM,                  sim_globalNumProcs     )

  call RuntimeParameters_get ("lrefine_min",                lrefineMin             )
  call RuntimeParameters_get ("lrefine_max",                lrefineMax             )
  call RuntimeParameters_get ("basenm",                     sim_baseName           )
  call RuntimeParameters_get ("sim_printBlockVariables",    sim_printBlockVariables)
  call RuntimeParameters_get ("xmax",                       sim_rmax               )
  call RuntimeParameters_get ("xmin",                       sim_rmin               )
  call RuntimeParameters_get ("ymax",                       sim_zmax               )
  call RuntimeParameters_get ("ymin",                       sim_zmin               )
  call RuntimeParameters_get ("zmax",                       sim_phimax             )
  call RuntimeParameters_get ("zmin",                       sim_phimin             )

  call ed_extractBeamdata    (1,"frequency",                sim_beamFrequency      )
  call ed_extractBeamdata    (1,"wavelength",               sim_beamWavelength     )

  if (lrefineMin /= lrefineMax) then
      call Driver_abortFlash ('[Simulation_init] ERROR: lrefine_min must match lrefine_max')
  end if

  if (lrefineMax > sim_refinementLevelMax) then
      call Driver_abortFlash ('[Simulation_init] ERROR: lrefine_max too large')
  end if

  sim_refinementLevel = lrefineMax

  call Grid_getGeometry (geometry)

  if ((NDIM /= 3) .or. (geometry /= CYLINDRICAL)  ) then
      call Driver_abortFlash ('Laser ring on 3D cylindrical can: geometry must be 3D cylindrical!')
  endif
!
!
!     ...Calculate the critical electron number density and set the electron number density
!        and the electron temperature (in Kelvin) in the can. Set the average Z number
!        throughout the can as 1.
!
!
  ratio      = sim_beamFrequency / ed_electronCharge
  sim_nc     = ed_electronMass * PI * ratio * ratio
  sim_nw     = sim_nc * 0.5
  sim_Tw     = 10.0 * sim_keV2Kelvin
  sim_Z      = 1.0
!
!
!     ...Calculate the inverse-bremsstrahlung rate at the center of the tube.
!        The Coulomb Factor is set equal to 1..
!
!
  lnLambda = 1.0

  sim_nuw = ed_inverseBremsstrahlungRate (sim_Z,             &
                                          ed_electronCharge, &
                                          ed_electronMass,   &
                                          ed_Boltzmann,      &
                                          sim_Tw,            &
                                          sim_nw,            &
                                          sim_nc,            &
                                          lnLambda           )

  return
end subroutine Simulation_init
