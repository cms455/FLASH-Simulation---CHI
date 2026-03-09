!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonEmission_init
!!
!! NAME
!!  
!!  ProtonEmission_init
!!
!! SYNOPSIS
!! 
!!  call ProtonEmission_init ()
!!
!! DESCRIPTION
!!
!!  Perform various initializations for the ProtonEmission unit.
!!
!! ARGUMENTS
!!
!!***

subroutine ProtonEmission_init ()

  use ProtonEmission_data

  use PhysicalConstants_interface, ONLY : PhysicalConstants_get

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  use Grid_interface,              ONLY : Grid_getMinCellSizes, &
                                          Grid_getGeometry

  use Driver_interface,            ONLY : Driver_abortFlash, &
                                          Driver_getComm,    &
                                          Driver_getMype,    &
                                          Driver_getNumProcs

  use Simulation_interface,        ONLY : Simulation_mapIntToStr

  use pem_interface,               ONLY : pem_printDetectorsData,     &
                                          pem_printEmissionBoxesData, &
                                          pem_printMainData,          &
                                          pem_setupDetectors,         &
                                          pem_setupProtons,           &
                                          pem_setupProtonSources,     &
                                          pem_setupScreenProtons,     &
                                          pem_statisticalInit,        &
                                          pem_statisticalSetSeed

#include "ProtonEmission.h"
#include "Flash.h"
#include "constants.h"

#ifdef FLASH_GRID_PARTICLES
#include "GridParticles.h"
#endif

  implicit none

  character (len = MAX_STRING_LENGTH) :: speciesLabel
  character (len = MAX_STRING_LENGTH) :: speciesRuntimeParameter
  character (len = MAX_STRING_LENGTH) :: xyFormat

  logical :: grid1D
  logical :: grid2D
  logical :: grid3D
  logical :: gridCartesian
  logical :: gridCylindrical
  logical :: gridSpherical
  logical :: gridPolar

  integer :: detector
  integer :: rpGeometry
  integer :: species
  integer :: unkIndex

  real    :: domainSizeX
  real    :: domainSizeY
  real    :: domainSizeZ
  real    :: fuelFractionD, fuelFractionHe3
  real    :: shortestEdge

  real    :: minCellSizes (1:MDIM)
!
!
!     ...Check, if proton emission is needed at all. If not, return at once.
!
!
  call RuntimeParameters_get ("useProtonEmission",     pem_useProtonEmission)

  if(.not. pem_useProtonEmission) return
!
!
!     ...Get the needed external data.
!
!
  call Driver_getMype        (GLOBAL_COMM,                       pem_globalMe                   )
  call Driver_getComm        (GLOBAL_COMM,                       pem_globalComm                 )
  call Driver_getNumProcs    (GLOBAL_COMM,                       pem_globalNumProcs             )
  call Driver_getMype        (  MESH_COMM,                       pem_meshMe                     )
  call Driver_getComm        (  MESH_COMM,                       pem_meshComm                   )
  call Driver_getNumProcs    (  MESH_COMM,                       pem_meshNumProcs               )

  call RuntimeParameters_get ("basenm",                          pem_baseName                   )
  call RuntimeParameters_get ("pem_appendOldDetectorFiles",      pem_appendOldDetectorFiles     )
  call RuntimeParameters_get ("pem_cellStepTolerance",           pem_cellStepTolerance          )
  call RuntimeParameters_get ("pem_cellWallThicknessFactor",     pem_cellWallThicknessFactor    )
  call RuntimeParameters_get ("pem_detailedTiming",              pem_detailedTiming             )
  call RuntimeParameters_get ("pem_detectorFileNameTimeStamp",   pem_detectorFileNameTimeStamp  )
  call RuntimeParameters_get ("pem_detectorXYwriteFormat",       pem_detectorXYwriteFormat      )
  call RuntimeParameters_get ("pem_emissionAmplificationFactor", pem_emissionAmplificationFactor)
  call RuntimeParameters_get ("pem_emissionConeHalfApexAngle",   pem_emissionConeHalfApexAngle  )
  call RuntimeParameters_get ("pem_emissionConeCenterX",         pem_emissionConeCenterX        )
  call RuntimeParameters_get ("pem_emissionConeCenterY",         pem_emissionConeCenterY        )
  call RuntimeParameters_get ("pem_emissionConeCenterZ",         pem_emissionConeCenterZ        )
  call RuntimeParameters_get ("pem_ignoreElectricalField",       pem_ignoreElectricalField      )
  call RuntimeParameters_get ("pem_ignoreMagneticField",         pem_ignoreMagneticField        )
  call RuntimeParameters_get ("pem_maxProtonCount",              pem_maxProtonCount             )
  call RuntimeParameters_get ("pem_numberOfDetectors",           pem_numberOfDetectors          )
  call RuntimeParameters_get ("pem_numberOfEmissionBoxes",       pem_numberOfEmissionBoxes      )
  call RuntimeParameters_get ("pem_opaqueBoundaries",            pem_opaqueBoundaries           )
  call RuntimeParameters_get ("pem_printDetectors",              pem_printDetectors             )
  call RuntimeParameters_get ("pem_printEmissionBoxes",          pem_printEmissionBoxes         )
  call RuntimeParameters_get ("pem_printMain",                   pem_printMain                  )
  call RuntimeParameters_get ("pem_printProtons",                pem_printProtons               )
  call RuntimeParameters_get ("pem_protonDeterminism",           pem_protonDeterminism          )
  call RuntimeParameters_get ("pem_randomNumberSeedIncrement",   pem_randomNumberSeedIncrement  )
  call RuntimeParameters_get ("pem_randomNumberSeedInitial",     pem_randomNumberSeedInitial    )
  call RuntimeParameters_get ("pem_RungeKuttaMethod",            pem_RungeKuttaMethod           )
  call RuntimeParameters_get ("pem_screenProtonBucketSize",      pem_screenProtonBucketSize     )
  call RuntimeParameters_get ("pem_useMaxTempReactivity",        pem_useMaxTempReactivity       )
  call RuntimeParameters_get ("pem_useMinTempReactivity",        pem_useMinTempReactivity       )
  call RuntimeParameters_get ("pem_useParabolicApproximation",   pem_useParabolicApproximation  )
  call RuntimeParameters_get ("threadProtonTrace",               pem_threadProtonTrace          )
  call RuntimeParameters_get ("xmin",                            pem_domainXmin                 )
  call RuntimeParameters_get ("xmax",                            pem_domainXmax                 )
  call RuntimeParameters_get ("ymin",                            pem_domainYmin                 )
  call RuntimeParameters_get ("ymax",                            pem_domainYmax                 )
  call RuntimeParameters_get ("zmin",                            pem_domainZmin                 )
  call RuntimeParameters_get ("zmax",                            pem_domainZmax                 )

  call PhysicalConstants_get ("Avogadro",                        pem_Avogadro                   )
  call PhysicalConstants_get ("Boltzmann",                       pem_Boltzmann                  )
  call PhysicalConstants_get ("speed of light",                  pem_speedOfLight               )
  call PhysicalConstants_get ("electron charge",                 pem_protonCharge               )
  call PhysicalConstants_get ("proton mass",                     pem_protonMass                 )
!
!
!     ...Read in the fuel fractions for each species.
!
!
  do species = 1, NSPECIES

     unkIndex = SPECIES_BEGIN + species - 1
     call Simulation_mapIntToStr (unkIndex, speciesLabel, MAPBLOCK_UNK)

     write (speciesRuntimeParameter,'(3a)') "pem_", trim (speciesLabel), "FuelFractionD"
     call RuntimeParameters_get (speciesRuntimeParameter, fuelFractionD)
     write (speciesRuntimeParameter,'(3a)') "pem_", trim (speciesLabel), "FuelFractionHe3"
     call RuntimeParameters_get (speciesRuntimeParameter, fuelFractionHe3)

     pem_speciesFuelFraction (EMPROTON_FUEL_D,   species) = fuelFractionD
     pem_speciesFuelFraction (EMPROTON_FUEL_HE3, species) = fuelFractionHe3

  end do
!
!
!     ...Check for problems.
!
!
  if (pem_numberOfDetectors < 1) then
      call Driver_abortFlash ("ProtonEmission_init: No proton detector defined!")
  end if

  if (pem_numberOfDetectors > PEM_MAXDETECTORS) then
      call Logfile_stampMessage ("ProtonEmission_init: ERROR")
      call Logfile_stampMessage ("# of detectors > maximum # of detector runtime parameters!")
      call Logfile_stampMessage ("Not enough detector runtime parameters created.")
      call Logfile_stampMessage ("Increase the maximum number of detector runtime parameters")
      call Logfile_stampMessage ("using the pem_maxDetectors=<number> setup option.")
      call Driver_abortFlash    ("ProtonEmission_init: Not enough detector runtime parameters. See Log File!")
  end if

  if (pem_numberOfEmissionBoxes > PEM_MAXEMISSIONBOXES) then
      call Logfile_stampMessage ("ProtonEmission_init: ERROR")
      call Logfile_stampMessage ("# of emission boxes > maximum # of emission boxes runtime parameters!")
      call Logfile_stampMessage ("Not enough emission boxes runtime parameters created.")
      call Logfile_stampMessage ("Increase the maximum number of emission boxes runtime parameters")
      call Logfile_stampMessage ("using the pem_maxEmissionBoxes=<number> setup option.")
      call Driver_abortFlash    ("ProtonEmission_init: Not enough emission boxes runtime parameters. See Log File!")
  end if

  if (pem_emissionConeHalfApexAngle < 0.0 .or. pem_emissionConeHalfApexAngle > 180.0) then
      call Driver_abortFlash ("ProtonEmission_init: Emission cone 1/2 apex angle not in range [0-180] degrees!")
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
!             domainErrorMarginX = (pem_domainXmax - pem_domainXmin) * pem_domainTolerance
!
!             computational domain xmin  =  pem_domainXmin - domainErrorMarginX
!             computational domain xmax  =  pem_domainXmin + domainErrorMarginX
!
!
  call Grid_getMinCellSizes (minCellSizes)

  domainSizeX  = pem_domainXmax - pem_domainXmin
  domainSizeY  = pem_domainYmax - pem_domainYmin
  domainSizeZ  = pem_domainZmax - pem_domainZmin

  shortestEdge = minval (minCellSizes (1:NDIM))

  pem_baseName                   = adjustl (pem_baseName)                          ! to get ready to use 'trim'
  pem_cellWallThickness          = shortestEdge * pem_cellWallThicknessFactor      ! in cm
  pem_domainErrorMarginX         = domainSizeX  * pem_domainTolerance              ! in cm
  pem_domainErrorMarginY         = domainSizeY  * pem_domainTolerance              ! in cm
  pem_domainErrorMarginZ         = domainSizeZ  * pem_domainTolerance              ! in cm
  pem_emissionConeAngleCos       = cosd (pem_emissionConeHalfApexAngle)            ! no units
  pem_emissionConeAngleSin       = sind (pem_emissionConeHalfApexAngle)            ! no units
  pem_emissionConeSphereFraction = 0.5 * (1.0 - pem_emissionConeAngleCos)          ! no units
  pem_infiniteTime               = huge (1.0)                                      ! in s
  pem_infiniteSpeed              = huge (1.0)                                      ! in cm/s
  pem_largestPositiveInteger     = huge (1)                                        ! no units
  pem_largestPositiveReal        = huge (1.0)                                      ! no units
  pem_notSetInteger              = - huge (1)                                      ! no units
  pem_notSetReal                 = - huge (1.0)                                    ! no units
  pem_protonChargePerMass        = pem_protonCharge / pem_protonMass               ! in esu/g
  pem_speedOfLightInv            = 1.0 / pem_speedOfLight                          ! in s/cm
  pem_speedOfLightSquared        = pem_speedOfLight * pem_speedOfLight             ! in cm^2/s^2
  pem_squareRoot4Pi              = sqrt (4.0 * PI)                                 ! no units
  pem_totalCountProtonsEmitted   = 0.0                                             ! in protons
  pem_unitRoundoff               = epsilon (1.0)                                   ! no units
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

  if (grid3D .and. gridCartesian)   pem_gridGeometry = GRID_3DCARTESIAN
  if (grid2D .and. gridCartesian)   pem_gridGeometry = GRID_2DCARTESIAN
  if (grid1D .and. gridCartesian)   pem_gridGeometry = GRID_1DCARTESIAN
  if (grid3D .and. gridCylindrical) pem_gridGeometry = GRID_3DCYLINDRICAL
  if (grid2D .and. gridCylindrical) pem_gridGeometry = GRID_2DCYLINDRICAL
  if (grid1D .and. gridCylindrical) pem_gridGeometry = GRID_1DCYLINDRICAL
  if (grid3D .and. gridSpherical)   pem_gridGeometry = GRID_3DSPHERICAL
  if (grid2D .and. gridSpherical)   pem_gridGeometry = GRID_2DSPHERICAL
  if (grid1D .and. gridSpherical)   pem_gridGeometry = GRID_1DSPHERICAL
  if (grid3D .and. gridPolar)       pem_gridGeometry = GRID_3DPOLAR
  if (grid2D .and. gridPolar)       pem_gridGeometry = GRID_2DPOLAR
  if (grid1D .and. gridPolar)       pem_gridGeometry = GRID_1DPOLAR
!
!
!    ...Before proceeding, catch the unsupported geometries (not needed or not
!       yet implemented). Only 3D-type geometries are supported.
!
!
  if (pem_gridGeometry == GRID_2DCARTESIAN   .or. &
      pem_gridGeometry == GRID_1DCARTESIAN   .or. &
      pem_gridGeometry == GRID_3DCYLINDRICAL .or. &
      pem_gridGeometry == GRID_1DCYLINDRICAL .or. &
      pem_gridGeometry == GRID_3DSPHERICAL   .or. &
      pem_gridGeometry == GRID_2DSPHERICAL   .or. &
      pem_gridGeometry == GRID_1DSPHERICAL   .or. &
      pem_gridGeometry == GRID_3DPOLAR       .or. &
      pem_gridGeometry == GRID_2DPOLAR       .or. &
      pem_gridGeometry == GRID_1DPOLAR) then

      call Driver_abortFlash ('[ProtonEmission_init] ERROR: unsupported geometry')
  end if
!
!
!     ...The following data is needed for moving the protons from block to block using
!        the grid particles unit.
!
!
#ifdef FLASH_GRID_PARTICLES
  pem_particleIndexCount = GRPT_ALL

  pem_particleIndexList (1:GRPT_ALL) = GRPT_RESET

  pem_particleIndexList (GRPT_POSX_IND) = EMPROTON_POSX
  pem_particleIndexList (GRPT_POSY_IND) = EMPROTON_POSY
  pem_particleIndexList (GRPT_POSZ_IND) = EMPROTON_POSZ
  pem_particleIndexList (GRPT_BLK_IND ) = EMPROTON_BLCK
  pem_particleIndexList (GRPT_PROC_IND) = EMPROTON_PROC
  pem_particleIndexList (GRPT_TAG_IND ) = EMPROTON_TAGS
#endif
!
!
!     ...Initialize the random number generator.
!
!
  call pem_statisticalInit    ()
  call pem_statisticalSetSeed (pem_randomNumberSeedInitial)
!
!
!     ...Set up the detectors and the proton arrays from input file.
!
!
  call pem_setupDetectors     ()
  call pem_setupProtons       ()
  call pem_setupProtonSources ()
  call pem_setupScreenProtons ()
!
!
!     ...Indicate the wish to start using the emission profile file. This inidicator
!        will be set false for the entire duration of the simulation after the file has
!        been first openend. The indicator serves the purpose of printing eventual headers
!        to the file. Set also the file name for the emission profile file.
!
!
  pem_initEmissionProfileFile = .true.
  pem_emissionProfileFileName = trim (pem_baseName) // "ProtonEmissionProfile.dat"
!
!
!     ...Prepare the format for writing lines of data to the detector(s). Set the screen
!        proton counter to zero. Since the screen protons accumulate with possible calls
!        to the proton emission routine during a simulation, this has to be set here.
!        Allocate the needed arrays on the master processor to be used for flushing screen
!        protons to disk (allocate single sized arrays on the other nodes to avoid
!        crashes in debug mode).
!
!
  write (xyFormat,'(i1,a)') 2, pem_detectorXYwriteFormat

  pem_screenProtonCount = 0

  pem_detectorLNwriteFormat   = "(" // trim (xyFormat) // ")"
  pem_detectorLNwriteFormat   = trim (pem_detectorLNwriteFormat)
  pem_screenProtonRecordCount = 2                                  ! just: x,y

  if (pem_globalMe == MASTER_PE) then
      allocate (pem_screenProtonCountOffsets (0:pem_globalNumProcs-1))
      allocate (pem_screenProtonCountProcs   (0:pem_globalNumProcs-1))
      allocate (pem_screenProtonBucketCount  (1:pem_numberOfDetectors))
      allocate (pem_screenProtonBuckets      (1:pem_screenProtonRecordCount, &
                                              1:pem_screenProtonBucketSize,  &
                                              1:pem_numberOfDetectors        ))
  else
      allocate (pem_screenProtonCountOffsets (0:0))
      allocate (pem_screenProtonCountProcs   (0:0))
      allocate (pem_screenProtonBucketCount  (1:1))
      allocate (pem_screenProtonBuckets      (1:1,1:1,1:1))
  end if
!
!
!     ...If requested, print some data.
!
!  
  if (pem_printMain)          call pem_printMainData          ()
  if (pem_printDetectors)     call pem_printDetectorsData     ()
  if (pem_printEmissionBoxes) call pem_printEmissionBoxesData ()
!
!
!    ...Ready!
!
!
  return
end subroutine ProtonEmission_init
