!!****if* source/diagnostics/ProtonEmission/ProtonEmissionMain/ProtonEmission_data
!!
!! NAME
!!
!!  ProtonEmission_data
!!
!! SYNOPSIS
!!
!!  use ProtonEmission_data
!!  
!! DESCRIPTION
!!
!!  Data module for ProtonEmission
!!  -----------------------------
!!   
!!   Legend: (P) means data that is set as (P)arameters
!!           (G) means data that is (G)et from other units (driver, physical constants, etc ...)
!!           (R) means data that is supplied as input through (R)untime parameters
!!           (C) means data that is (C)alculated internally by the proton emission code
!!
!!   pem_appendOldDetectorFiles      (R) : Should protons be appended to existing detector files (for restart runs)?
!!   pem_Avogadro                    (G) : Avogadro's constant (local copy)
!!   pem_badTiltingAxis              (P) : An internal criterion for having chosen a wrong tilting axis
!!   pem_baseName                    (R) : The simulation base name
!!   pem_Boltzmann                   (G) : Boltzmann's constant (local copy)
!!   pem_cellBfield                  (C) : Holds the magnetic field (x,y,z)-components for all cells within a block
!!   pem_cellBoundary                (C) : Holds the boundary indicators for all cells within a block
!!   pem_cellCenters[X,Y,Z]          (C) : Holds the center (x,y,z)-coordinates for all cells within a block
!!   pem_cellEdges[X,Y,Z]            (C) : Holds the edge (x,y,z)-coordinates for all cells within a block
!!   pem_cellEfield                  (C) : Holds the electric field (x,y,z)-components for all cells within a block
!!   pem_cellFuelFraction            (C) : Will hold the number fraction of each atomic fuel for a particular cell
!!   pem_cellStepTolerance           (R) : The allowed cell fractional error (units = cell edge) for a proton path step
!!   pem_cellWallThickness           (C) : The cells for each block are treated as having this wall thickness
!!   pem_cellWallThicknessFactor     (R) : This factor x the smallest cell edge gives the final cell wall thickness
!!   pem_currentStepNumber           (G) : Stores the current step number of the simulation
!!   pem_degrees2rad                 (P) : Angular conversion factor from degrees -> rad
!!   pem_detailedTiming              (R) : If true, proton creation, transport and detector file writing is timed
!!   pem_detectorFileNameTimeStamp   (R) : If true (default), a time stamp is added to each detector file name
!!   pem_detectorFileNames           (C) : Holds the detector files name
!!   pem_detectorFileUnits           (C) : Holds the detector files unit number
!!   pem_detectorLNwriteFormat       (C) : Format string for writing out a data line to detector file(s)
!!   pem_detectorsAreSetup           (C) : Logical indicator showing if the proton detectors have been set up
!!   pem_detectorXYwriteFormat       (R) : Format string to write emission proton (x,y) pairs to detector file(s)
!!   pem_domainErrorMargin[X,Y,Z]    (C) : Computational error margins for domain x,y,z boundaries
!!   pem_domainTolerance             (P) : Relative accuracy for computing the domain error margins
!!   pem_domain[X,Y,Z|min,max]       (R) : The domain bounding box
!!   pem_emissionAmplificationFactor (R) : Globally amplifies the number of emitted protons in each cell
!!   pem_emissionBuckets             (C) : Contains for each processor its emission bucket number
!!   pem_emissionConeAngleCos        (C) : The cosine of the half apex cone angle
!!   pem_emissionConeAngleSin        (C) : The sine of the half apex cone angle
!!   pem_emissionConeCenter[X,Y,Z]   (R) : The center (x,y,z) position of the proton emission cone
!!   pem_emissionConeHalfApexAngle   (R) : The proton emission half apex cone angle (in degrees, range 0-180)
!!   pem_emissionConeSphereFraction  (C) : Volume/surface fraction of the emission cone wrt the complete sphere
!!   pem_emissionProfileFileName     (C) : File name for writing out the emission profile (useful for master only)
!!   pem_emissionProfileFileUnit     (C) : File unit number for the emission profile (useful for master only)
!!   pem_emissionProtonCount         (C) : Emission proton count for each timestep over all processors
!!   pem_globalComm                  (C) : Global MPI communicator
!!   pem_globalMe                    (C) : Rank of global processor
!!   pem_globalNumProcs              (C) : Number of processors of the global communicator
!!   pem_gridGeometry                (C) : Handle to identify the geometrical setup of the calculation
!!   pem_ignoreElectricalField       (R) : Should the electric field be ignored when protons move through domain?
!!   pem_ignoreMagneticField         (R) : Should the magnetic field be ignored when protons move through domain?
!!   pem_infiniteTime                (C) : The infinite time value
!!   pem_infiniteSpeed               (C) : The infinite speed value
!!   pem_initDetectorFiles           (C) : Indicates, if opening of the detector file(s) should be initialized
!!   pem_initEmissionProfileFile     (C) : Indicates, if opening of the emission profile file should be initialized
!!   pem_Joule2erg                   (P) : Energy conversion factor from Joule -> erg
!!   pem_Kelvin2keV                  (P) : Temperature conversion factor from Kelvin -> keV
!!   pem_largestPositiveInteger      (C) : The largest positive integer representable on the current run
!!   pem_largestPositiveReal         (C) : The largest positive real number representable on the current run
!!   pem_maxProtonCount              (R) : Memory reserved for emission/screen protons
!!   pem_meshComm                    (C) : Mesh MPI communicator
!!   pem_meshMe                      (C) : Rank of mesh processor
!!   pem_meshNumProcs                (C) : Number of processors of the mesh communicator
!!   pem_MeV2erg                     (P) : Energy conversion factor from MeV -> erg
!!   pem_microns2cm                  (P) : Length conversion factor from microns -> cm
!!   pem_mpiScreenProtonType         (C) : Screen proton type structure for mpi communications
!!   pem_normalizedTolerance         (P) : Maximum allowed deviation from 1.0 for normalization on unit vectors
!!   pem_notSetInteger               (C) : Extreme value (-huge) used for initializing integers
!!   pem_notSetReal                  (C) : Extreme value (-huge) used for initializing reals
!!   pem_numberOfDetectors           (R) : Number of detectors to set up the proton emission environment
!!   pem_numberOfEmissionBoxes       (R) : Number of emission boxes to be used (if none, the whole domain will emit)
!!   pem_numberOfEmissionBuckets     (C) : Number of proton emission buckets (due to proton memory constrains)
!!   pem_opaqueBoundaries            (R) : If true, the protons do not go through cells belonging to boundaries
!!   pem_orthogonalTolerance         (P) : Maximum allowed deviation from 0.0 for orthogonalization on unit vectors
!!   pem_particleIndexCount          (C) : Number of particle indices to be used for particle block moving
!!   pem_particleIndexList           (C) : List of particle indices to be used for particle block moving
!!   pem_printDetectors              (R) : Logical keyword activating printing of detector data
!!   pem_printEmissionBoxes          (R) : Logical keyword activating printing of emission boxes data
!!   pem_printMain                   (R) : Logical keyword activating printing of main data
!!   pem_printProtons                (R) : Logical keyword activating printing of proton data
!!   pem_protonBlockID               (C) : All different proton block ID's on a processor
!!   pem_protonBlockIDCount          (C) : Number of different proton block ID's on a processor
!!   pem_protonCharge                (G) : Proton charge (local copy)
!!   pem_protonChargePerMass         (C) : Proton charge per mass
!!   pem_protonCount                 (C) : Proton count on each processor at any stage of the calculation
!!   pem_protonDeterminism           (R) : If true, Grid Unit will use the Sieve Algorithm to move proton particles
!!   pem_protonMass                  (G) : Proton mass (local copy)
!!   pem_protonNumberBlockID         (C) : Number of protons for each proton block ID on a processor
!!   pem_protonReactionCount         (C) : Contains the proton counts for all proton reactions that are coded
!!   pem_protonReactionSpeed         (C) : Contains the proton speeds for all proton reactions that are coded
!!   pem_protons                     (C) : Two dimensional array to keep information about each emitted proton
!!   pem_protonsOnBlockBoundary      (C) : True, if the current set of protons is considered to be on a block boundary
!!   pem_randomNumberSeedArray       (C) : Will hold the seeds for the random number generator
!!   pem_randomNumberSeedIncrement   (R) : Sets the seed increment for the random number generator
!!   pem_randomNumberSeedInitial     (R) : Sets the initial seeds for the random number generator
!!   pem_RungeKuttaMethod            (R) : Specifies the Runge Kutta method to be used for proton tracing.
!!   pem_screenProtonBucketCount     (C) : Counts how many screen protons are currently in screen proton bucket
!!   pem_screenProtonBucketSize      (R) : Bucket size for flushing out screen protons to disk
!!   pem_screenProtonCount           (C) : Screen proton count on each processor at any stage of the calculation
!!   pem_screenProtonCountOffsets    (C) : Screen proton count offsets info for master processor
!!   pem_screenProtonCountProcs      (C) : Screen proton count for each processor info for master processor
!!   pem_screenProtonRecordCount     (C) : Screen proton record count (currently 2: x,y) 
!!   pem_screenProtons               (C) : Screen proton array to record emitted protons on detector screen
!!   pem_speciesFuelFraction         (C) : Stores the fuel fractions for each fuel type for each species
!!   pem_speedOfLight                (G) : Speed of light (local copy)
!!   pem_speedOfLightInv             (C) : The inverse of the speed of light
!!   pem_speedOfLightSquared         (C) : The square of the speed of light
!!   pem_squareRoot4Pi               (C) : The square root of 4 pi (to convert FLASH magnetic B to Gauss units)
!!   pem_tagStart                    (C) : Initial value for tags (always 0)
!!   pem_threadProtonTrace           (R) : If true, it activates the threaded section of the proton tracing
!!   pem_totalCountProtonsEmitted    (C) : The total number of protons emitted at any stage during an application
!!   pem_unitRoundoff                (C) : The machine epsilon. This + 1.0 is different from 1.0
!!   pem_useMaxTempReactivity        (R) : If true, maximum temperature reactivity is used when T > validity limit
!!   pem_useMinTempReactivity        (R) : If true, minimum temperature reactivity is used when T < validity limit
!!   pem_useParabolicApproximation   (R) : If true, the parabolic path approximation is used whenever possible
!!   pem_useProtonEmission           (R) : Switch to turn on/off proton emission at run time
!!
!!
!!  Explanation of the entries for the emission protons, screen protons, detectors and emission boxes
!!  -------------------------------------------------------------------------------------------------
!!
!!   array pem_protons (index1 , index2):
!!
!!     index1                    (C) : Integer handle for the emission proton properties
!!     index2                    (C) : Emission proton counting index
!!
!!   array pem_screenProtons (index1 , index2):
!!
!!     index1                    (C) : Integer handle for the screen proton properties
!!     index2                    (C) : Screen proton counting index
!!
!!   type detectorType:
!!
!!     axisXunitX                (C) : detector X axis unit vector x-component
!!     axisXunitY                (C) : detector X axis unit vector y-component
!!     axisXunitZ                (C) : detector X axis unit vector z-component
!!     axisYunitX                (C) : detector Y axis unit vector x-component
!!     axisYunitY                (C) : detector Y axis unit vector y-component
!!     axisYunitZ                (C) : detector Y axis unit vector z-component
!!     centerX                   (R) : detector center x-coordinate
!!     centerY                   (R) : detector center y-coordinate
!!     centerZ                   (R) : detector center z-coordinate
!!     normalX                   (R) : detector normal vector x-coordinate
!!     normalY                   (R) : detector normal vector y-coordinate
!!     normalZ                   (R) : detector normal vector z-coordinate
!!     pinholeDist2Det           (R) : pinhole center distance from the detector center
!!     pinholeRadius             (R) : pinhole radius
!!     pinholeX                  (C) : pinhole center x-coordinate
!!     pinholeY                  (C) : pinhole center y-coordinate
!!     pinholeZ                  (C) : pinhole center z-coordinate
!!     protonCount               (C) : cumulative number of protons recorded (master processor only)
!!     sideLength                (R) : side length of the square detector (in cm)
!!     sideLengthHalf            (C) : half of the side length of the square detector
!!     sideLengthInv             (C) : inverse of the side length of the square detector
!!     sideTiltingAngle          (R) : side tilting angle from tilting axis (in degrees)
!!     sideTiltingAxis           (R) : global coordinate axis to be used for side tilting ('x','y' or 'z')
!!
!!   type emissionBoxType:
!!
!!     cornerLX                  (R) : emmision box lower bounding box corner x-coordinate
!!     cornerLY                  (R) : emmision box lower bounding box corner y-coordinate
!!     cornerLZ                  (R) : emmision box lower bounding box corner z-coordinate
!!     cornerUX                  (R) : emmision box upper bounding box corner x-coordinate
!!     cornerUY                  (R) : emmision box upper bounding box corner y-coordinate
!!     cornerUZ                  (R) : emmision box upper bounding box corner z-coordinate
!!
!!***

Module ProtonEmission_data

  implicit none

#include "constants.h"
#include "ProtonEmission.h"
#include "Flash.h"

#ifdef FLASH_GRID_PARTICLES
# include "GridParticles.h"
#endif

  character (len = MAX_STRING_LENGTH), save :: pem_baseName
  character (len = 24               ), save :: pem_detectorLNwriteFormat
  character (len = 10               ), save :: pem_detectorXYwriteFormat
  character (len = MAX_STRING_LENGTH), save :: pem_emissionProfileFileName
  character (len = MAX_STRING_LENGTH), save :: pem_RungeKuttaMethod

  logical, save :: pem_appendOldDetectorFiles
  logical, save :: pem_detailedTiming
  logical, save :: pem_detectorFileNameTimeStamp
  logical, save :: pem_detectorsAreSetup = .false.
  logical, save :: pem_ignoreElectricalField
  logical, save :: pem_ignoreMagneticField
  logical, save :: pem_opaqueBoundaries
  logical, save :: pem_initDetectorFiles
  logical, save :: pem_initEmissionProfileFile
  logical, save :: pem_printDetectors
  logical, save :: pem_printEmissionBoxes
  logical, save :: pem_printMain
  logical, save :: pem_printProtons
  logical, save :: pem_protonDeterminism
  logical, save :: pem_protonsOnBlockBoundary
  logical, save :: pem_threadProtonTrace
  logical, save :: pem_useMaxTempReactivity
  logical, save :: pem_useMinTempReactivity
  logical, save :: pem_useParabolicApproximation
  logical, save :: pem_useProtonEmission

  integer, save :: pem_currentStepNumber
  integer, save :: pem_emissionProfileFileUnit
  integer, save :: pem_emissionProtonCount
  integer, save :: pem_globalComm
  integer, save :: pem_globalMe
  integer, save :: pem_globalNumProcs
  integer, save :: pem_gridGeometry
  integer, save :: pem_largestPositiveInteger
  integer, save :: pem_maxProtonCount
  integer, save :: pem_meshComm
  integer, save :: pem_meshMe
  integer, save :: pem_meshNumProcs
  integer, save :: pem_mpiScreenProtonType
  integer, save :: pem_notSetInteger
  integer, save :: pem_numberOfDetectors
  integer, save :: pem_numberOfEmissionBoxes
  integer, save :: pem_numberOfEmissionBuckets
  integer, save :: pem_randomNumberSeedIncrement
  integer, save :: pem_randomNumberSeedInitial
  integer, save :: pem_particleIndexCount
  integer, save :: pem_protonBlockIDCount
  integer, save :: pem_protonCount
  integer, save :: pem_screenProtonBucketSize
  integer, save :: pem_screenProtonCount
  integer, save :: pem_screenProtonRecordCount
  integer, save :: pem_tagStart = 0

#ifdef FLASH_GRID_PARTICLES
  integer, save :: pem_particleIndexList (1:GRPT_ALL)
#endif

  real,    save :: pem_Avogadro
  real,    save :: pem_Boltzmann
  real,    save :: pem_cellStepTolerance
  real,    save :: pem_cellWallThickness
  real,    save :: pem_cellWallThicknessFactor
  real,    save :: pem_domainErrorMarginX
  real,    save :: pem_domainErrorMarginY
  real,    save :: pem_domainErrorMarginZ
  real,    save :: pem_domainXmax
  real,    save :: pem_domainXmin
  real,    save :: pem_domainYmax
  real,    save :: pem_domainYmin
  real,    save :: pem_domainZmax
  real,    save :: pem_domainZmin
  real,    save :: pem_emissionAmplificationFactor
  real,    save :: pem_emissionConeAngleCos
  real,    save :: pem_emissionConeAngleSin
  real,    save :: pem_emissionConeCenterX
  real,    save :: pem_emissionConeCenterY
  real,    save :: pem_emissionConeCenterZ
  real,    save :: pem_emissionConeHalfApexAngle
  real,    save :: pem_emissionConeSphereFraction
  real,    save :: pem_infiniteTime
  real,    save :: pem_infiniteSpeed
  real,    save :: pem_largestPositiveReal
  real,    save :: pem_notSetReal
  real,    save :: pem_protonCharge
  real,    save :: pem_protonChargePerMass
  real,    save :: pem_protonMass
  real,    save :: pem_speedOfLight
  real,    save :: pem_speedOfLightInv
  real,    save :: pem_speedOfLightSquared
  real,    save :: pem_squareRoot4Pi
  real,    save :: pem_totalCountProtonsEmitted
  real,    save :: pem_unitRoundoff

  real,    parameter :: pem_badTiltingAxis      = 1.e-4
  real,    parameter :: pem_degrees2rad         = 1.74532925199433e-2
  real,    parameter :: pem_domainTolerance     = 1.e-12
  real,    parameter :: pem_Joule2erg           = 1.e+7
  real,    parameter :: pem_Kelvin2keV          = 8.617328149741e-8
  real,    parameter :: pem_MeV2erg             = 1.602176565e-6
  real,    parameter :: pem_microns2cm          = 1.e-4
  real,    parameter :: pem_normalizedTolerance = 1.e-10
  real,    parameter :: pem_orthogonalTolerance = 1.e-10

  type detectorType
    real                :: axisXunitX
    real                :: axisXunitY
    real                :: axisXunitZ
    real                :: axisYunitX
    real                :: axisYunitY
    real                :: axisYunitZ
    real                :: centerX
    real                :: centerY
    real                :: centerZ
    real                :: normalX
    real                :: normalY
    real                :: normalZ
    real                :: pinholeDist2Det
    real                :: pinholeRadius
    real                :: pinholeX
    real                :: pinholeY
    real                :: pinholeZ
    real                :: protonCount
    real                :: sideLength
    real                :: sideLengthHalf
    real                :: sideLengthInv
    real                :: sideTiltingAngle
    character (len = 1) :: sideTiltingAxis
  end type detectorType

  type emissionBoxType
    real                :: cornerLX
    real                :: cornerLY
    real                :: cornerLZ
    real                :: cornerUX
    real                :: cornerUY
    real                :: cornerUZ
  end type emissionBoxType

  real, save :: pem_cellFuelFraction    (1:EMPROTON_FUEL_COUNT)
  real, save :: pem_protonReactionCount (1:EMPROTON_REACTION_COUNT)
  real, save :: pem_protonReactionSpeed (1:EMPROTON_REACTION_COUNT)
  real, save :: pem_speciesFuelFraction (1:EMPROTON_FUEL_COUNT, 1:NSPECIES)

  real,                                save, allocatable :: pem_cellCentersX             (:)
  real,                                save, allocatable :: pem_cellCentersY             (:)
  real,                                save, allocatable :: pem_cellCentersZ             (:)
  real,                                save, allocatable :: pem_cellEdgesX               (:)
  real,                                save, allocatable :: pem_cellEdgesY               (:)
  real,                                save, allocatable :: pem_cellEdgesZ               (:)
  character (len = MAX_STRING_LENGTH), save, allocatable :: pem_detectorFileNames        (:)
  integer,                             save, allocatable :: pem_detectorFileUnits        (:)
  type (detectorType),                 save, allocatable :: pem_detectors                (:)
  type (emissionBoxType),              save, allocatable :: pem_emissionBoxes            (:)
  integer,                             save, allocatable :: pem_emissionBuckets          (:)     ! each processor
  integer,                             save, allocatable :: pem_protonBlockID            (:)
  integer,                             save, allocatable :: pem_protonNumberBlockID      (:)
  integer,                             save, allocatable :: pem_randomNumberSeedArray    (:)
  integer,                             save, allocatable :: pem_screenProtonBucketCount  (:)     ! master processor
  integer,                             save, allocatable :: pem_screenProtonCountOffsets (:)     ! master processor
  integer,                             save, allocatable :: pem_screenProtonCountProcs   (:)     ! master processor
  real,                                save, allocatable :: pem_protons                  (:,:)
  real,                                save, allocatable :: pem_screenProtons            (:,:)
  real,                                save, allocatable :: pem_cellBoundary             (:,:,:)
  real,                                save, allocatable :: pem_screenProtonBuckets      (:,:,:) ! (prop, cnt, det)
  real,                                save, allocatable :: pem_cellBfield               (:,:,:,:)
  real,                                save, allocatable :: pem_cellEfield               (:,:,:,:)

end Module ProtonEmission_data
