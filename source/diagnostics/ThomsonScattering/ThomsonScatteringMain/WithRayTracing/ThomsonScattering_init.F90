!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ThomsonScattering_init
!!
!! NAME
!!  
!!  ThomsonScattering_init
!!
!! SYNOPSIS
!! 
!!  call ThomsonScattering_init ()
!!
!! DESCRIPTION
!!
!!  Perform various initializations for the ThomsonScattering unit.
!!
!! ARGUMENTS
!!
!!***

subroutine ThomsonScattering_init ()

  use ThomsonScattering_data

  use PhysicalConstants_interface, ONLY : PhysicalConstants_get

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  use Grid_interface,              ONLY : Grid_getMinCellSizes, &
                                          Grid_getGeometry

  use Driver_interface,            ONLY : Driver_abortFlash, &
                                          Driver_getComm,    &
                                          Driver_getMype,    &
                                          Driver_getNumProcs

  use Logfile_interface,           ONLY : Logfile_stampMessage

  use thsc_interface,              ONLY : thsc_loadExternalData,      &
                                          thsc_printDetectorsData,    &
                                          thsc_printLaserBeamsData,   &
                                          thsc_printMainData,         &
                                          thsc_printPulsesData,       &
                                          thsc_printSpeciesData,      &
                                          thsc_setAtomNames,          &
                                          thsc_setAtomWeights,        &
                                          thsc_setupDetectors,        &
                                          thsc_setupLaserBeams,       &
                                          thsc_setupPulses,           &
                                          thsc_setupRays,             &
                                          thsc_setupSpecies

#include "ThomsonScattering.h"
#include "Flash.h"
#include "constants.h"

#ifdef FLASH_GRID_PARTICLES
#include "GridParticles.h"
#endif

  implicit none

  logical :: grid1D
  logical :: grid2D
  logical :: grid3D
  logical :: gridCartesian
  logical :: gridCylindrical
  logical :: gridSpherical
  logical :: gridPolar

  integer :: maxRaysDetectors
  integer :: maxRaysLaserBeams
  integer :: rpGeometry

  real    :: c,e,m
  real    :: domainSizeX
  real    :: domainSizeY
  real    :: domainSizeZ
  real    :: shortestEdge

  real    :: minCellSizes (1:MDIM)
!
!
!     ...Check, if Thomson scattering is needed at all. If not, return at once.
!
!
  call RuntimeParameters_get ("useThomsonScattering",     thsc_useThomsonScattering)

  if(.not.thsc_useThomsonScattering) return
!
!
!     ...Get the needed external data.
!
!
  call Driver_getMype        (GLOBAL_COMM,                        thsc_globalMe                  )
  call Driver_getComm        (GLOBAL_COMM,                        thsc_globalComm                )
  call Driver_getNumProcs    (GLOBAL_COMM,                        thsc_globalNumProcs            )
  call Driver_getMype        (  MESH_COMM,                        thsc_meshMe                    )
  call Driver_getComm        (  MESH_COMM,                        thsc_meshComm                  )
  call Driver_getNumProcs    (  MESH_COMM,                        thsc_meshNumProcs              )

  call RuntimeParameters_get ("basenm",                           thsc_baseName                  )
  call RuntimeParameters_get ("thsc_cellTimeEnergyDeposition",    thsc_cellTimeEnergyDeposition  )
  call RuntimeParameters_get ("thsc_cellWallThicknessFactor",     thsc_cellWallThicknessFactor   )
  call RuntimeParameters_get ("thsc_detectorWriteFormatX",        thsc_detectorWriteFormatX      )
  call RuntimeParameters_get ("thsc_detectorWriteFormatY",        thsc_detectorWriteFormatY      )
  call RuntimeParameters_get ("xmax",                             thsc_domainXmax                )
  call RuntimeParameters_get ("xmin",                             thsc_domainXmin                )
  call RuntimeParameters_get ("ymax",                             thsc_domainYmax                )
  call RuntimeParameters_get ("ymin",                             thsc_domainYmin                )
  call RuntimeParameters_get ("zmax",                             thsc_domainZmax                )
  call RuntimeParameters_get ("zmin",                             thsc_domainZmin                )
  call RuntimeParameters_get ("thsc_enforcePositiveNele",         thsc_enforcePositiveNele       )
  call RuntimeParameters_get ("thsc_enforcePositiveTele",         thsc_enforcePositiveTele       )
  call RuntimeParameters_get ("thsc_maxRayCount",                 thsc_maxRayCount               )
  call RuntimeParameters_get ("thsc_numberOfDetectors",           thsc_numberOfDetectors         )
  call RuntimeParameters_get ("thsc_numberOfLaserBeams",          thsc_numberOfLaserBeams        )
  call RuntimeParameters_get ("thsc_numberOfPulses",              thsc_numberOfPulses            )
  call RuntimeParameters_get ("thsc_printEnergyInfo",             thsc_printEnergyInfo           )
  call RuntimeParameters_get ("thsc_printLaserBeams",             thsc_printLaserBeams           )
  call RuntimeParameters_get ("thsc_printDetectors",              thsc_printDetectors            )
  call RuntimeParameters_get ("thsc_printMain",                   thsc_printMain                 )
  call RuntimeParameters_get ("thsc_printPulses",                 thsc_printPulses               )
  call RuntimeParameters_get ("thsc_printRays",                   thsc_printRays                 )
  call RuntimeParameters_get ("thsc_printSpecies",                thsc_printSpecies              )
  call RuntimeParameters_get ("thsc_rayDeterminism",              thsc_rayDeterminism            )
  call RuntimeParameters_get ("thsc_rayZeroPower",                thsc_rayZeroPower              )
  call RuntimeParameters_get ("thsc_recalculateCellData",         thsc_recalculateCellData       )
  call RuntimeParameters_get ("threadThscRayTrace",               thsc_threadRayTrace            )

  call PhysicalConstants_get ("Avogadro",                         thsc_Avogadro                  )
  call PhysicalConstants_get ("Boltzmann",                        thsc_Boltzmann                 )
  call PhysicalConstants_get ("speed of light",                   thsc_speedOfLight              )
  call PhysicalConstants_get ("electron charge",                  thsc_electronCharge            )
  call PhysicalConstants_get ("electron mass",                    thsc_electronMass              )
  call PhysicalConstants_get ("proton mass",                      thsc_protonMass                )
  call PhysicalConstants_get ("amu",                              thsc_atomicMassUnit            )
!
!
!     ...Check for problems.
!
!
  if (thsc_numberOfLaserBeams < 1) then
      call Driver_abortFlash ("ThomsonScattering_init: No Thomson scattering laser beam defined!")
  end if

  if (thsc_numberOfLaserBeams > THSC_MAXLASERBEAMS) then
      call Logfile_stampMessage ("ThomsonScattering_init: ERROR")
      call Logfile_stampMessage ("# of laser beams > maximum # of laser beam runtime parameters!")
      call Logfile_stampMessage ("Not enough laser beam runtime parameters created.")
      call Logfile_stampMessage ("Increase the maximum number of laser beam runtime parameters")
      call Logfile_stampMessage ("using the thsc_maxLaserBeams=<number of laser beams> setup option.")
      call Driver_abortFlash    ("ThomsonScattering_init: Not enough laser beam runtime parameters. See Log File!")
  end if

  if (thsc_numberOfDetectors < 1) then
      call Driver_abortFlash ("ThomsonScattering_init: No Thomson scattering detector defined!")
  end if

  if (thsc_numberOfDetectors > THSC_MAXDETECTORS) then
      call Logfile_stampMessage ("ThomsonScattering_init: ERROR")
      call Logfile_stampMessage ("# of detectors > maximum # of detector runtime parameters!")
      call Logfile_stampMessage ("Not enough detector runtime parameters created.")
      call Logfile_stampMessage ("Increase the maximum number of detector runtime parameters")
      call Logfile_stampMessage ("using the thsc_maxDetectors=<number of detectors> setup option.")
      call Driver_abortFlash    ("ThomsonScattering_init: Not enough detector runtime parameters. See Log File!")
  end if
!
!
!     ...Set some needed data. Specify the infinite time and the thickness of
!        the cell walls. The cell wall thickness is dependent of the length of the
!        shortest possible cell edge. The infinite time and velocity is set as
!        the largest possible floating point number representable on the machine.
!
!        Set also the computational domain. This is the domain obtained from the user
!        defined domain + the margin for rounding errors. Hence the computational
!        domain is slightly larger than the user defined domain. The use of the
!        computational domain is necessary for judging if protons hit the domain or not.
!        The computational domain is defined as follows, depending on the size
!        of each domain dimension (only X coordinate is shown, the others are the same):
!
!             domainErrorMarginX = (thsc_domainXmax - thsc_domainXmin) * thsc_domainTolerance
!
!             computational domain xmin  =  thsc_domainXmin - domainErrorMarginX
!             computational domain xmax  =  thsc_domainXmax + domainErrorMarginX
!
!
  c = thsc_speedOfLight     ! in cm/s
  e = thsc_electronCharge   ! in esu = g^(1/2) cm^(3/2) s^(-1)
  m = thsc_electronMass     ! in g

  call Grid_getMinCellSizes (minCellSizes)

  domainSizeX  = thsc_domainXmax - thsc_domainXmin
  domainSizeY  = thsc_domainYmax - thsc_domainYmin
  domainSizeZ  = thsc_domainZmax - thsc_domainZmin
  shortestEdge = minval (minCellSizes (1:NDIM))

  thsc_baseName               = adjustl (thsc_baseName)                           ! remove blank characters
  thsc_cellWallThickness      = shortestEdge * thsc_cellWallThicknessFactor       ! in cm
  thsc_detectorWriteFormatX   = adjustl (thsc_detectorWriteFormatX)               ! remove blank characters
  thsc_detectorWriteFormatY   = adjustl (thsc_detectorWriteFormatY)               ! remove blank characters
  thsc_domainErrorMarginX     = domainSizeX  * thsc_domainTolerance               ! in cm
  thsc_domainErrorMarginY     = domainSizeY  * thsc_domainTolerance               ! in cm
  thsc_domainErrorMarginZ     = domainSizeZ  * thsc_domainTolerance               ! in cm
  thsc_electronRadius         = e * e / (m * c * c)                               ! in cm
  thsc_energyInTotal          = 0.0                                               ! in erg
  thsc_energyOutTotal         = 0.0                                               ! in erg
  thsc_energyProfileFileName  = trim (thsc_baseName) // "ThscEnergyProfile.dat"
  thsc_infiniteTime           = huge (1.0)                                        ! in s
  thsc_infiniteSpeed          = huge (1.0)                                        ! in cm/s
  thsc_largestPositiveInteger = huge (1)                                          ! no units
  thsc_largestPositiveReal    = huge (1.0)                                        ! no units
  thsc_monitorFileName        = trim (thsc_baseName) // "ThscMonitor.dat"
  thsc_notSetInteger          = - huge (1)                                        ! no units
  thsc_notSetReal             = - huge (1.0)                                      ! no units
  thsc_plasmaFrequencyFactor  = sqrt (4 * PI * e * e)                             ! in esu = g^(1/2) cm^(3/2) s^(-1)
  thsc_speedOfLightInv        = 1.0 / c                                           ! in s/cm
  thsc_speedOfLightSquared    = c * c                                             ! in cm^2/s^2
  thsc_squareRoot4Pi          = sqrt (4.0 * PI)                                   ! no units
  thsc_totalScatteredPower    = 0.0                                               ! in erg/s
  thsc_unitRoundoff           = epsilon (1.0)                                     ! no units
!
!
!    ...Create a handle to the current geometry.
!
!
  grid3D = (NDIM == 3)
  grid2D = (NDIM == 2)
  grid1D = (NDIM == 1)

  call Grid_getGeometry (rpGeometry)

  gridCartesian   = (rpGeometry == CARTESIAN)
  gridCylindrical = (rpGeometry == CYLINDRICAL)
  gridSpherical   = (rpGeometry == SPHERICAL)
  gridPolar       = (rpGeometry == POLAR)

  if (grid3D .and. gridCartesian)   thsc_gridGeometry = GRID_3DCARTESIAN
  if (grid2D .and. gridCartesian)   thsc_gridGeometry = GRID_2DCARTESIAN
  if (grid1D .and. gridCartesian)   thsc_gridGeometry = GRID_1DCARTESIAN
  if (grid3D .and. gridCylindrical) thsc_gridGeometry = GRID_3DCYLINDRICAL
  if (grid2D .and. gridCylindrical) thsc_gridGeometry = GRID_2DCYLINDRICAL
  if (grid1D .and. gridCylindrical) thsc_gridGeometry = GRID_1DCYLINDRICAL
  if (grid3D .and. gridSpherical)   thsc_gridGeometry = GRID_3DSPHERICAL
  if (grid2D .and. gridSpherical)   thsc_gridGeometry = GRID_2DSPHERICAL
  if (grid1D .and. gridSpherical)   thsc_gridGeometry = GRID_1DSPHERICAL
  if (grid3D .and. gridPolar)       thsc_gridGeometry = GRID_3DPOLAR
  if (grid2D .and. gridPolar)       thsc_gridGeometry = GRID_2DPOLAR
  if (grid1D .and. gridPolar)       thsc_gridGeometry = GRID_1DPOLAR
!
!
!    ...Before proceeding, catch the unsupported geometries (not needed or not
!       yet implemented). Only 3D-type geometries are supported.
!
!
  if (thsc_gridGeometry == GRID_2DCARTESIAN   .or. &
      thsc_gridGeometry == GRID_1DCARTESIAN   .or. &
      thsc_gridGeometry == GRID_3DCYLINDRICAL .or. &
      thsc_gridGeometry == GRID_1DCYLINDRICAL .or. &
      thsc_gridGeometry == GRID_3DSPHERICAL   .or. &
      thsc_gridGeometry == GRID_2DSPHERICAL   .or. &
      thsc_gridGeometry == GRID_1DSPHERICAL   .or. &
      thsc_gridGeometry == GRID_3DPOLAR       .or. &
      thsc_gridGeometry == GRID_2DPOLAR       .or. &
      thsc_gridGeometry == GRID_1DPOLAR) then

      call Driver_abortFlash ('[ThomsonScattering_init] ERROR: unsupported geometry')
  end if
!
!
!     ...The following data is needed for moving the rays from block to block using
!        the grid particles unit. The rays are essentially treated as particles.
!
!
#ifdef FLASH_GRID_PARTICLES
  thsc_particleIndexCount = GRPT_ALL

  thsc_particleIndexList (1:GRPT_ALL) = GRPT_RESET

  thsc_particleIndexList (GRPT_POSX_IND) = TRAY_POSX
  thsc_particleIndexList (GRPT_POSY_IND) = TRAY_POSY
  thsc_particleIndexList (GRPT_POSZ_IND) = TRAY_POSZ
  thsc_particleIndexList (GRPT_BLK_IND ) = TRAY_BLCK
  thsc_particleIndexList (GRPT_PROC_IND) = TRAY_PROC
  thsc_particleIndexList (GRPT_TAG_IND ) = TRAY_TAGS
#endif
!
!
!     ...Prepare the format for writing lines of data to the detector(s).
!
!
  thsc_detectorWriteFormatLN = "(" // trim (thsc_detectorWriteFormatX) // "," &
                                   // trim (thsc_detectorWriteFormatY) // ")"
  thsc_detectorWriteFormatLN = trim (adjustl (thsc_detectorWriteFormatLN))
!
!
!     ...Set up the pulses, beams, detectors, rays and species for the current simulation.
!        Pulses need to be set up before the laser beams.
!
!
  call thsc_setAtomNames       ()
  call thsc_setAtomWeights     ()
  call thsc_setupPulses        ()
  call thsc_setupLaserBeams    ()
  call thsc_setupDetectors     ()
  call thsc_setupRays          ()
  call thsc_setupSpecies       ()
!
!
!     ...Check, if the supplied ray memory is sufficient to hold at least one entire set
!        of rays from all the laser beams and detectors specified. The maximum number of
!        rays over the entire sets of laser beams and detectors is determined and checked.
!
!
  maxRaysLaserBeams = maxval (thsc_laserBeams (1:thsc_numberOfLaserBeams) % numberOfRays)
  maxRaysDetectors  = maxval (thsc_detectors  (1:thsc_numberOfDetectors)  % numberOfRays)

  if (thsc_maxRayCount < max (maxRaysLaserBeams , maxRaysDetectors)) then
      call Driver_abortFlash ('[ThomsonScattering_init] ERROR: # of rays of laser/detector > max ray memory!')
  end if
!
!
!     ...Load external data sitting in data files.
!
!
  call thsc_loadExternalData      ()
!
!
!     ...If requested, print some data.
!
!  
  if (thsc_printMain)       call thsc_printMainData       ()
  if (thsc_printPulses)     call thsc_printPulsesData     ()
  if (thsc_printLaserBeams) call thsc_printLaserBeamsData ()
  if (thsc_printDetectors)  call thsc_printDetectorsData  ()
  if (thsc_printSpecies)    call thsc_printSpeciesData    ()
!
!
!    ...Ready!
!
!
  return
end subroutine ThomsonScattering_init
