!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/ThomsonScattering_data
!!
!! NAME
!!
!!  ThomsonScattering_data
!!
!! SYNOPSIS
!!
!!  use ThomsonScattering_data
!!  
!! DESCRIPTION
!!
!!  Data module for ThomsonScattering
!!  ---------------------------------
!!   
!!   Legend: (P) means data that is set as (P)arameters
!!           (G) means data that is (G)et from other units (driver, physical constants, etc ...)
!!           (R) means data that is supplied as input through (R)untime parameters
!!           (C) means data that is (C)alculated internally by the Thomson scattering code
!!           (L) means data that is (L)oaded from external tables
!!
!!           Nele = electron number density
!!           Tele = electron temperature
!!
!!   thsc_atomicAvalues               (C) : Relative mass number (in AMU) of all unique atoms present in the simulation
!!   thsc_atomicMassUnit              (G) : Atomic mass unit AMU (1/12 of atomic mass of Carbon 12) in g
!!   thsc_atomicZvalues               (C) : Atomic number of all unique atoms present in the current simulation
!!   thsc_atomName                    (C) : Name of atomic elements
!!   thsc_atomWeight                  (C) : Atomic weight of atomic elements
!!   thsc_Avogadro                    (G) : Avogadro's constant (local copy)
!!   thsc_badTorsionAxis              (P) : An internal criterion for having chosen a wrong torsion axis
!!   thsc_baseName                    (R) : The simulation base name
!!   thsc_Boltzmann                   (G) : Boltzmann's constant (local copy)
!!   thsc_cellCenters                 (C) : Holds the center coordinates for all cells within a block
!!   thsc_cellDensity                 (C) : Holds the mass density for all cells within a block
!!   thsc_cellEdges                   (C) : Holds the edge coordinates for all cells within a block
!!   thsc_cellGradNele                (C) : Holds the Nele gradient for all cells within a block
!!   thsc_cellGradTele                (C) : Holds the Tele gradient for all cells within a block
!!   thsc_cellIR                      (C) : 2D array containing cell specific data for an IR cell
!!   thsc_cellIRrayCountI             (C) : Array containing number of incident (I) laser rays for an IR cell
!!   thsc_cellIRrayCountS             (C) : Array containing number of scattered (S) detector rays for an IR cell
!!   thsc_cellIRrayI                  (C) : 3D array containing all data for all laser (I) rays for all IR cells
!!   thsc_cellIRrayS                  (C) : 3D array containing all data for all detector (S) rays for all IR cells
!!   thsc_cellIRstored                (C) : Logical array showing if cell specific data for an IR cell has been stored
!!   thsc_cellNele                    (C) : Holds the Nele values for all cells within a block
!!   thsc_cellTele                    (C) : Holds the Tele values for all cells within a block
!!   thsc_cellVolume                  (C) : Holds the cell's volume for all cells within a block
!!   thsc_cellWallThickness           (C) : The cells for each block are treated as having this wall thickness
!!   thsc_cellWallThicknessFactor     (R) : This factor x the smallest cell edge gives the final cell wall thickness
!!   thsc_cellZbar                    (C) : Holds the Zbar values for all cells within a block
!!   thsc_currentStepNumber           (G) : Stores the current step number of the simulation
!!   thsc_degrees2rad                 (P) : Angular conversion factor from degrees -> rad
!!   thsc_detectorFilesID             (C) : Holds the detector files ID number
!!   thsc_detectorFilesName           (C) : Will hold the detector files name
!!   thsc_detectors                 (R,C) : An array of special type, containing all the detectors info (see below)
!!   thsc_detectorsAreSetup           (C) : Logical indicator showing if the proton detectors have been set up
!!   thsc_detectorWriteFormatLN       (C) : Format string for writing out a single spectrum line to detector file(s)
!!   thsc_detectorWriteFormatX        (R) : Format string for writing out the x-axis data to detector file(s)
!!   thsc_detectorWriteFormatY        (R) : Format string for writing out the y-axis data to detector file(s)
!!   thsc_domainErrorMargin[X,Y,Z]    (C) : Computational error margins for domain x,y,z boundaries
!!   thsc_domainTolerance             (P) : Relative accuracy for computing the domain error margins
!!   thsc_domain[X,Y,Z|min,max]       (R) : The domain bounding box
!!   thsc_dZfunctionTableImag         (L) : The table of imaginary derivative Z (dispersion) function values
!!   thsc_dZfunctionTableReal         (L) : The table of real derivative Z (dispersion) function values
!!   thsc_electronCharge              (G) : Electron charge in esu (local copy)
!!   thsc_electronMass                (G) : Electron mass in g (local copy)
!!   thsc_electronRadius              (C) : The classical electron radius in cm
!!   thsc_energyInTimestep            (C) : Laser energy pumped into the domain at each time step
!!   thsc_energyInTotal               (C) : Total laser energy pumped into the domain
!!   thsc_energyOutTimestep           (C) : Unused Laser energy exiting the domain at each time step
!!   thsc_energyOutTotal              (C) : Total (unused) laser energy exiting the domain
!!   thsc_energyProfileFileName       (C) : The file name for writing out the Thomson scattering energy profile
!!   thsc_energyProfileFileUnit       (C) : The file unit number for the file where the energy profile is written
!!   thsc_enforcePositiveNele         (R) : Rescale the Nele gradient such that it is always >= 0?
!!   thsc_enforcePositiveTele         (R) : Rescale the Tele gradient such that it is always >= 0?
!!   thsc_globalComm                  (C) : Global MPI communicator
!!   thsc_globalMe                    (C) : Rank of global processor
!!   thsc_globalNumProcs              (C) : Number of processors of the global communicator
!!   thsc_gridGeometry                (C) : Handle to identify the geometrical setup of the calculation
!!   thsc_Hz2rad                      (P) : Frequency conversion factor from Hz -> rad
!!   thsc_infinitePower               (C) : The infinite power value
!!   thsc_infiniteTime                (C) : The infinite time value
!!   thsc_Joule2erg                   (P) : Energy conversion factor from Joule -> erg
!!   thsc_laserBeamDepositedEnergy    (C) : Logical array controlling status of each beams energy deposition
!!   thsc_laserBeams                (R,C) : An array of special type, containing all the laser beams info (see below)
!!   thsc_laserBeamsAreSetup          (C) : Logical indicator showing if the laser beams have been set up
!!   thsc_largestPositiveInteger      (C) : The largest positive integer representable on the current run
!!   thsc_largestPositiveReal         (C) : The largest positive real number representable on the current run
!!   thsc_localIrayCount              (C) : Local laser (I) ray count on each processor
!!   thsc_localIRcellCount            (C) : Local interaction region cell count on each processor
!!   thsc_localSrayCount              (C) : Local detector (S) ray count on each processor
!!   thsc_maxIRcellIrayCount          (C) : Maximum number of laser (I) rays per IR cell per processor found
!!   thsc_maxIRcellSrayCount          (C) : Maximum number of detector (S) rays per IR cell per processor found
!!   thsc_maxPulseSections            (R) : Maximum number of [time|power] sections per pulse
!!   thsc_maxRayCount                 (R) : Maximum number of rays per processor expected
!!   thsc_meshComm                    (C) : Mesh MPI communicator
!!   thsc_meshMe                      (C) : Rank of mesh processor
!!   thsc_meshNumProcs                (C) : Number of processors of the mesh communicator
!!   thsc_MeV2erg                     (P) : Energy conversion factor from MeV -> erg
!!   thsc_microns2cm                  (P) : Length conversion factor from microns -> cm
!!   thsc_monitorFileName             (C) : File name for monitoring Thomson scattering progress (master only)
!!   thsc_monitorFileUnit             (C) : File unit # for monitoring Thomson scattering progress (master only)
!!   thsc_nanometers2cm               (P) : Length conversion factor from nanometers -> cm
!!   thsc_normalizedTolerance         (P) : Maximum allowed deviation from 1.0 for normalization on unit vectors
!!   thsc_notSetInteger               (C) : Extreme value (-huge) used for initializing integers
!!   thsc_notSetReal                  (C) : Extreme value (-huge) used for initializing reals
!!   thsc_numberOfAtoms               (C) : Number of unique atoms present in the current simulation
!!   thsc_numberOfDetectors           (R) : Number of detectors to set up the Thomson scattering environment
!!   thsc_numberOfLaserBeams          (R) : Number of laser beams to set up the Thomson scattering environment
!!   thsc_numberOfPulses              (R) : Number of different kinds of pulses to be used
!!   thsc_numberOfSpecies             (G) : Total number of species for current simulation (copied from Flash.h)
!!   thsc_orthogonalTolerance         (P) : Maximum allowed deviation from 0.0 for orthogonalization on unit vectors
!!   thsc_particleIndexCount          (C) : Number of particle indices to be used for particle block moving
!!   thsc_particleIndexList           (C) : List of particle indices to be used for particle block moving
!!   thsc_plasmaFrequencyFactor       (C) : Useful combination of constants: sqrt (4 pi * elementary charge^2)
!!   thsc_printEnergyInfo             (R) : Logical keyword activating printing of energy info
!!   thsc_printLaserBeams             (R) : Logical keyword activating printing of laser beam data
!!   thsc_printDetectors              (R) : Logical keyword activating printing of detector data
!!   thsc_printMain                   (R) : Logical keyword activating printing of main data
!!   thsc_printPulses                 (R) : Logical keyword activating printing of pulse data
!!   thsc_printRays                   (R) : Print details about each Thomson ray currently generated?
!!   thsc_printSpecies                (R) : Print details about the species present in the current simulation?
!!   thsc_protonMass                  (G) : Proton mass (local copy)
!!   thsc_pulses                      (R) : An array of special type, containing all the pulses info (see below)
!!   thsc_pulsesAreSetup              (C) : Logical indicator showing if the pulses have been set up
!!   thsc_pulseNumberOfSections       (R) : Number of [time|power] sections for each pulse
!!   thsc_rad2degrees                 (P) : Angular conversion factor from rad -> degrees
!!   thsc_rad2Hz                      (P) : Frequency conversion factor from rad -> Hz
!!   thsc_rayBlockID                  (C) : Array containing all different ray block ID's on a processor
!!   thsc_rayBlockIDCount             (C) : Number of different ray block ID's on a processor
!!   thsc_rayCount                    (C) : Ray count on each processor at any stage of the calculation
!!   thsc_rayDeterminism              (R) : If true, Grid Unit will use the Sieve Algorithm to move the ray particle.
!!   thsc_rayNumberBlockID            (C) : Array containing the number of rays for each ray block ID on a processor
!!   thsc_rays                        (C) : 2D array to keep information about each ray (see below)
!!   thsc_rayZeroPower                (R) : A laser ray having power below this value is considered powerless
!!   thsc_recalculateCellData         (R) : If true, the Thomson scattering calculates its own cell data for each block
!!   thsc_speciesAtomicAvalues        (G) : Real array (j,i) containing j-th atomic A value for i-th species
!!   thsc_speciesAtomicMFractions     (G) : Real array (j,i) containing j-th atomic mass fraction for i-th species
!!   thsc_speciesAtomicNFractions     (G) : Real array (j,i) containing j-th atomic number fraction for i-th species
!!   thsc_speciesAtomicZvalues        (G) : Integer array (j,i) containing j-th atomic Z value for i-th species
!!   thsc_speciesMaxAtoms             (C) : Maximum number of atoms per species
!!   thsc_speciesNumberOfAtoms        (G) : Number of atoms for each species
!!   thsc_speedOfLight                (G) : Speed of light (local copy)
!!   thsc_speedOfLightInv             (C) : The inverse of the speed of light
!!   thsc_speedOfLightSquared         (C) : The square of the speed of light
!!   thsc_squareRoot4Pi               (C) : The square root of 4 pi (to convert FLASH magnetic B to Gauss units)
!!   thsc_tagStart                    (C) : Initial value for tags (always 0)
!!   thsc_scatteredPower              (C) : Intermediate 1D array to accumulate the scattered power per timestep
!!   thsc_threadRayTrace              (R) : If true, it activates the threaded section of the ray tracing
!!   thsc_totalAtomicElements         (P) : The total number of atomic elements that can be handled
!!   thsc_totalScatteredPower         (C) : The total power scattered and recorded over all detectors
!!   thsc_unitRoundoff                (C) : The machine epsilon. This + 1.0 is different from 1.0
!!   thsc_useThomsonScattering        (R) : Switch to turn on/off Thomson scattering at run time
!!
!!
!!  Explanation of the entries for the rays, pulses, detected rays, beams, and detectors
!!  ------------------------------------------------------------------------------------
!!
!!   array thsc_rays (index1 , index2):
!!
!!     index1                    (C) : Integer handle for the ray properties
!!     index2                    (C) : Ray counting index
!!
!!   type pulseType:
!!
!!     pulsePower                (R) : The power of the pulse at the pulse time below
!!     pulseTime                 (R) : The pulse time in terms of simulation time
!!
!!   type laserBeamType:
!!
!!     crossSectionFunctionType  (R) : Function type to determine weights in the laser beams cross section
!!     dimensionality            (C) : Dimensionality of the laser beam
!!     distanceLens2Target       (C) : Will contain the distance from the lens to the target
!!     frequency                 (C) : Laser frequency of laser beam in Hz
!!     gaussianCenterMajor       (R) : The gaussian center location along the major semiaxis in cm
!!     gaussianCenterMinor       (R) : The gaussian center location along the minor semiaxis in cm
!!     gaussianExponent          (R) : The gaussian exponent for the laser beam cross section
!!     gaussianRadiusMajor       (R) : The gaussian radius (e-folding length) along the major semiaxis in cm
!!     gaussianRadiusMinor       (R) : The gaussian radius (e-folding length) along the minor semiaxis in cm
!!     gridSeed                  (C) : Integer seed for random ray positions
!!     lensSemiAxisMajor         (R) : Length of major lens semiaxis of the laser beam in cm
!!     lensSemiAxisMinor         (C) : Length of minor lens semiaxis of the laser beam in cm
!!     lensX                     (R) : Lens center x-coordinate
!!     lensY                     (R) : Lens center y-coordinate
!!     lensZ                     (R) : Lens center z-coordinate
!!     noEnergyDeposition        (R) : If true, no energy deposition is performed
!!     numberOfRays              (R) : Number of rays in laser beam
!!     omega                     (C) : Angular laser frequency of laser beam in rad/s (2pi * Hz frequency)
!!     polarizationAngle         (R) : Angle between the polarization plane and the scattering plane in radians
!!     pulseNumber               (R) : Pulse ID number, characterizing laser beam power in time
!!     pulseStartingTime         (C) : Pulse starting time
!!     pulseEndingTime           (C) : Pulse ending time
!!     semiAxisMajorTorsionAngle (R) : Angle wrt torsion axis of major (target + lens) semiaxis
!!     semiAxisMajorTorsionAxis  (R) : Torsion axis of major (target + lens) semiaxis
!!     semiAxisUnitMajorX        (C) : Unit vector x-component of major (target + lens) semiaxis
!!     semiAxisUnitMajorY        (C) : Unit vector y-component of major (target + lens) semiaxis
!!     semiAxisUnitMajorZ        (C) : Unit vector z-component of major (target + lens) semiaxis
!!     semiAxisUnitMinorX        (C) : Unit vector x-component of minor (target + lens) semiaxis
!!     semiAxisUnitMinorY        (C) : Unit vector y-component of minor (target + lens) semiaxis
!!     semiAxisUnitMinorZ        (C) : Unit vector z-component of minor (target + lens) semiaxis
!!     target2LensMagnification  (C) : The magnification factor for target -> lens data
!!     targetSemiAxisMajor       (R) : Length of major target semiaxis of the laser beam in cm
!!     targetSemiAxisMinor       (R) : Length of minor target semiaxis of the laser beam in cm
!!     targetX                   (R) : Target center x-coordinate
!!     targetY                   (R) : Target center y-coordinate
!!     targetZ                   (R) : Target center z-coordinate
!!     wavelength              (R,C) : Laser wavelength of laser beam (input in nm, converted to cm)
!!
!!   type detectorType:
!!
!!     dimensionality            (C) : Dimensionality of the detector
!!     distanceLens2Target       (C) : Will contain the distance from the lens to the target
!!     gridSeed                  (C) : Integer seed for random ray positions
!!     laserBeam                 (R) : The detector records the spectrum from this laser beam ID 
!!     lensSemiAxisMajor         (R) : Length of major lens semiaxis of the detector in cm
!!     lensSemiAxisMinor         (C) : Length of minor lens semiaxis of the detector in cm
!!     lensSurfaceArea           (C) : Lens surface area of the detector in cm^2
!!     lensX                     (R) : Lens center x-coordinate
!!     lensY                     (R) : Lens center y-coordinate
!!     lensZ                     (R) : Lens center z-coordinate
!!     noRayDeflection           (R) : If true, laser -> detector rays will not be deflected
!!     noRayPowerLoss            (R) : If true, laser -> detector rays will experience no power loss
!!     numberOfRays              (R) : Number of rays to be launched from detector
!!     numberOfSpecPoints        (R) : Number of spectral points for spectrum recording
!!     omegas                    (C) : Pointer to array for spectrum recording angular frequencies (in rad/s)
!!     omegasBin                 (C) : Pointer to array for spectrum recording angular frequency bin sizes (in rad/s)
!!     screenSpectralFlux        (R) : If true, screen output is in power/frequency (default). Otherwise in power
!!     screenWavelengths         (R) : If true, screen output is in wavelengths (default). Otherwise in frequencies
!!     scatteredPower            (C) : Pointer to array for spectrum recording of scattered power
!!     semiAxisMajorTorsionAngle (R) : Angle wrt torsion axis of major (target + lens) semiaxis
!!     semiAxisMajorTorsionAxis  (R) : Torsion axis of major (target + lens) semiaxis
!!     semiAxisUnitMajorX        (C) : Unit vector x-component of major (target + lens) semiaxis
!!     semiAxisUnitMajorY        (C) : Unit vector y-component of major (target + lens) semiaxis
!!     semiAxisUnitMajorZ        (C) : Unit vector z-component of major (target + lens) semiaxis
!!     semiAxisUnitMinorX        (C) : Unit vector x-component of minor (target + lens) semiaxis
!!     semiAxisUnitMinorY        (C) : Unit vector y-component of minor (target + lens) semiaxis
!!     semiAxisUnitMinorZ        (C) : Unit vector z-component of minor (target + lens) semiaxis
!!     skipTimeResolve           (R) : If true, skip time resolve into time-tagged files
!!     target2LensMagnification  (C) : The magnification factor for target -> lens data
!!     targetSemiAxisMajor       (R) : Length of major target semiaxis of the detector in cm
!!     targetSemiAxisMinor       (R) : Length of minor target semiaxis of the detector in cm
!!     targetX                   (R) : Target center x-coordinate
!!     targetY                   (R) : Target center y-coordinate
!!     targetZ                   (R) : Target center z-coordinate
!!     useRelativityTerm         (R) : Should the 1st order v/c correction of 2 * omega / omegaI be used?
!!     wavelengthBin             (C) : Spectral recording wavelength bin size (in cm)
!!     wavelengthMin           (R,C) : Minimum recording spectral wavelength (input in nm, converted to cm)
!!     wavelengthMax           (R,C) : Maximum recording spectral wavelength (input in nm, converted to cm)
!!     wavelengths               (C) : Pointer to array for spectrum recording wavelengths (in nm)
!!
!!***

Module ThomsonScattering_data

  implicit none

#include "constants.h"
#include "ThomsonScattering.h"
#include "Flash.h"

#ifdef FLASH_GRID_PARTICLES
#include "GridParticles.h"
#endif

  character (len = MAX_STRING_LENGTH), save :: thsc_baseName
  character (len = MAX_STRING_LENGTH), save :: thsc_detectorWriteFormatLN
  character (len = MAX_STRING_LENGTH), save :: thsc_detectorWriteFormatX
  character (len = MAX_STRING_LENGTH), save :: thsc_detectorWriteFormatY
  character (len = MAX_STRING_LENGTH), save :: thsc_energyProfileFileName   ! used by master processor only
  character (len = MAX_STRING_LENGTH), save :: thsc_monitorFileName         ! used by master processor only

  logical, save :: thsc_cellTimeEnergyDeposition
  logical, save :: thsc_detectorsAreSetup           = .false.
  logical, save :: thsc_enforcePositiveNele
  logical, save :: thsc_enforcePositiveTele
  logical, save :: thsc_laserBeamsAreSetup          = .false.
  logical, save :: thsc_printEnergyInfo
  logical, save :: thsc_printLaserBeams
  logical, save :: thsc_printDetectors
  logical, save :: thsc_printMain
  logical, save :: thsc_printPulses
  logical, save :: thsc_printRays
  logical, save :: thsc_printSpecies
  logical, save :: thsc_pulsesAreSetup              = .false.
  logical, save :: thsc_rayDeterminism
  logical, save :: thsc_recalculateCellData
  logical, save :: thsc_threadRayTrace
  logical, save :: thsc_useThomsonScattering

  integer, save :: thsc_currentStepNumber
  integer, save :: thsc_energyProfileFileUnit
  integer, save :: thsc_globalComm
  integer, save :: thsc_globalMe
  integer, save :: thsc_globalNumProcs
  integer, save :: thsc_gridGeometry
  integer, save :: thsc_largestPositiveInteger
  integer, save :: thsc_localIrayCount
  integer, save :: thsc_localIRcellCount
  integer, save :: thsc_localSrayCount
  integer, save :: thsc_maxIRcellIrayCount
  integer, save :: thsc_maxIRcellSrayCount
  integer, save :: thsc_maxPulseSections
  integer, save :: thsc_maxRayCount
  integer, save :: thsc_meshComm
  integer, save :: thsc_meshMe
  integer, save :: thsc_meshNumProcs
  integer, save :: thsc_monitorFileUnit         ! used by master processor only
  integer, save :: thsc_notSetInteger
  integer, save :: thsc_numberOfAtoms
  integer, save :: thsc_numberOfDetectors
  integer, save :: thsc_numberOfLaserBeams
  integer, save :: thsc_numberOfPulses
  integer, save :: thsc_numberOfSpecies
  integer, save :: thsc_particleIndexCount
  integer, save :: thsc_rayBlockIDCount
  integer, save :: thsc_rayCount
  integer, save :: thsc_speciesMaxAtoms
  integer, save :: thsc_tagStart = 0

#ifdef FLASH_GRID_PARTICLES
  integer, save :: thsc_particleIndexList (1:GRPT_ALL)
#endif

  real,    save :: thsc_atomicMassUnit
  real,    save :: thsc_Avogadro
  real,    save :: thsc_Boltzmann
  real,    save :: thsc_cellWallThickness
  real,    save :: thsc_cellWallThicknessFactor
  real,    save :: thsc_domainErrorMarginX
  real,    save :: thsc_domainErrorMarginY
  real,    save :: thsc_domainErrorMarginZ
  real,    save :: thsc_domainXmax
  real,    save :: thsc_domainXmin
  real,    save :: thsc_domainYmax
  real,    save :: thsc_domainYmin
  real,    save :: thsc_domainZmax
  real,    save :: thsc_domainZmin
  real,    save :: thsc_electronCharge
  real,    save :: thsc_electronMass
  real,    save :: thsc_electronRadius
  real,    save :: thsc_energyInTimestep
  real,    save :: thsc_energyInTotal
  real,    save :: thsc_energyOutTimestep
  real,    save :: thsc_energyOutTotal
  real,    save :: thsc_infiniteTime
  real,    save :: thsc_infiniteSpeed
  real,    save :: thsc_largestPositiveReal
  real,    save :: thsc_notSetReal
  real,    save :: thsc_plasmaFrequencyFactor
  real,    save :: thsc_protonMass
  real,    save :: thsc_rayZeroPower
  real,    save :: thsc_speedOfLight
  real,    save :: thsc_speedOfLightInv
  real,    save :: thsc_speedOfLightSquared
  real,    save :: thsc_squareRoot4Pi
  real,    save :: thsc_totalScatteredPower
  real,    save :: thsc_unitRoundoff

  real,    parameter :: thsc_badTorsionAxis      = 1.e-4
  real,    parameter :: thsc_degrees2rad         = PI/180.0
  real,    parameter :: thsc_domainTolerance     = 1.e-12
  real,    parameter :: thsc_Hz2rad              = 2*PI
  real,    parameter :: thsc_Joule2erg           = 1.e+7
  real,    parameter :: thsc_Kelvin2keV          = 1.0 / 11604.5221e3
  real,    parameter :: thsc_MeV2erg             = 1.6021766208e-6
  real,    parameter :: thsc_microns2cm          = 1.e-4
  real,    parameter :: thsc_nanometers2cm       = 1.e-7
  real,    parameter :: thsc_normalizedTolerance = 1.e-10
  real,    parameter :: thsc_orthogonalTolerance = 1.e-10
  real,    parameter :: thsc_rad2degrees         = 180.0/PI
  real,    parameter :: thsc_rad2Hz              = 1.0/(2*PI)
  integer, parameter :: thsc_totalAtomicElements = 100
  real,    parameter :: thsc_unitCharge          = 1.6021766208e-19         ! electron charge in C

  type laserBeamType
    character (len = BEAM_STRING_LENGTH) :: crossSectionFunctionType
    integer                              :: dimensionality
    real                                 :: distanceLens2Target
    real                                 :: frequency
    real                                 :: gaussianCenterMajor
    real                                 :: gaussianCenterMinor
    real                                 :: gaussianExponent
    real                                 :: gaussianRadiusMajor
    real                                 :: gaussianRadiusMinor
    integer                              :: gridSeed
    real                                 :: lensSemiAxisMajor
    real                                 :: lensSemiAxisMinor
    real                                 :: lensX
    real                                 :: lensY
    real                                 :: lensZ
    logical                              :: noEnergyDeposition
    integer                              :: numberOfRays
    real                                 :: omega
    real                                 :: polarizationAngle
    integer                              :: pulseNumber
    real                                 :: pulseStartingTime
    real                                 :: pulseEndingTime
    real                                 :: semiAxisMajorTorsionAngle
    character (len = 1)                  :: semiAxisMajorTorsionAxis
    real                                 :: semiAxisUnitMajorX
    real                                 :: semiAxisUnitMajorY
    real                                 :: semiAxisUnitMajorZ
    real                                 :: semiAxisUnitMinorX
    real                                 :: semiAxisUnitMinorY
    real                                 :: semiAxisUnitMinorZ
    real                                 :: target2LensMagnification
    real                                 :: targetSemiAxisMajor
    real                                 :: targetSemiAxisMinor
    real                                 :: targetX
    real                                 :: targetY
    real                                 :: targetZ
    real                                 :: wavelength
  end type laserBeamType

  type pulseType
    real :: pulsePower
    real :: pulseTime
  end type pulseType

  type detectorType
    integer                              :: dimensionality
    real                                 :: distanceLens2Target
    integer                              :: gridSeed
    integer                              :: laserBeam
    real                                 :: lensSemiAxisMajor
    real                                 :: lensSemiAxisMinor
    real                                 :: lensSurfaceArea
    real                                 :: lensX
    real                                 :: lensY
    real                                 :: lensZ
    logical                              :: noRayDeflection
    logical                              :: noRayPowerLoss
    integer                              :: numberOfRays
    integer                              :: numberOfSpecPoints
    real, pointer                        :: omegas (:)
    real, pointer                        :: omegasBin (:)
    real, pointer                        :: scatteredPower (:)
    logical                              :: screenSpectralFlux
    logical                              :: screenWavelengths
    real                                 :: semiAxisMajorTorsionAngle
    character (len = 1)                  :: semiAxisMajorTorsionAxis
    real                                 :: semiAxisUnitMajorX
    real                                 :: semiAxisUnitMajorY
    real                                 :: semiAxisUnitMajorZ
    real                                 :: semiAxisUnitMinorX
    real                                 :: semiAxisUnitMinorY
    real                                 :: semiAxisUnitMinorZ
    logical                              :: skipTimeResolve
    real                                 :: target2LensMagnification
    real                                 :: targetSemiAxisMajor
    real                                 :: targetSemiAxisMinor
    real                                 :: targetX
    real                                 :: targetY
    real                                 :: targetZ
    logical                              :: useRelativityTerm
    real                                 :: wavelengthBin
    real                                 :: wavelengthMin
    real                                 :: wavelengthMax
    real, pointer                        :: wavelengths (:)
  end type detectorType
!!
!!
!!  Fixed arrays
!!  
!!
  real, save :: thsc_dZfunctionTableImag (1:2001)
  real, save :: thsc_dZfunctionTableReal (1:2001)
!!
!!
!!  Allocatable arrays
!!  
!!
#define MSL MAX_STRING_LENGTH

  real,                 save, allocatable :: thsc_atomicAvalues            (:)
  integer,              save, allocatable :: thsc_atomicZvalues            (:)
  character (len=12),   save, allocatable :: thsc_atomName                 (:)
  real,                 save, allocatable :: thsc_atomWeight               (:)
  real,                 save, allocatable :: thsc_cellCenters              (:,:)
  real,                 save, allocatable :: thsc_cellDensity              (:,:,:)
  real,                 save, allocatable :: thsc_cellEdges                (:,:)
  real,                 save, allocatable :: thsc_cellGradNele             (:,:,:,:)
  real,                 save, allocatable :: thsc_cellGradTele             (:,:,:,:)
  real,                 save, allocatable :: thsc_cellIR                   (:,:)       !        (data, IR-cell)
  integer,              save, allocatable :: thsc_cellIRrayCountI          (:)         !              (IR-cell)
  integer,              save, allocatable :: thsc_cellIRrayCountS          (:)         !              (IR-cell)
  real,                 save, allocatable :: thsc_cellIRrayI               (:,:,:)     ! (data, I-ray, IR-cell)
  real,                 save, allocatable :: thsc_cellIRrayS               (:,:,:)     ! (data, S-ray, IR-cell)
  logical,              save, allocatable :: thsc_cellIRstored             (:)         !              (IR-cell)
  real,                 save, allocatable :: thsc_cellNele                 (:,:,:)
  real,                 save, allocatable :: thsc_cellTele                 (:,:,:)
  real,                 save, allocatable :: thsc_cellVolume               (:,:,:)
  real,                 save, allocatable :: thsc_cellZbar                 (:,:,:)
  integer,              save, allocatable :: thsc_detectorFilesID          (:)
  character (len=MSL),  save, allocatable :: thsc_detectorFilesName        (:)
  type (detectorType),  save, allocatable :: thsc_detectors                (:)
  logical,              save, allocatable :: thsc_laserBeamDepositedEnergy (:)         ! (beam)
  type (laserBeamType), save, allocatable :: thsc_laserBeams               (:)
  integer,              save, allocatable :: thsc_pulseNumberOfSections    (:)
  type (pulseType),     save, allocatable :: thsc_pulses                   (:,:)
  integer,              save, allocatable :: thsc_rayBlockID               (:)
  integer,              save, allocatable :: thsc_rayNumberBlockID         (:)
  real,                 save, allocatable :: thsc_rays                     (:,:) 
  real,                 save, allocatable :: thsc_scatteredPower           (:)         ! (frequencies/wavelength)
  real,                 save, allocatable :: thsc_speciesAtomicAvalues     (:,:)       ! (atom, species)
  real,                 save, allocatable :: thsc_speciesAtomicNFractions  (:,:)       ! (atom, species)
  integer,              save, allocatable :: thsc_speciesAtomicZvalues     (:,:)       ! (atom, species)
  real,                 save, allocatable :: thsc_speciesAvaluesInverse    (:)         !       (species)
  integer,              save, allocatable :: thsc_speciesNumberOfAtoms     (:)         !       (species)
  integer,              save, allocatable :: thsc_speciesUniqueAtoms       (:,:)       ! (atom, species)

#undef MSL

end Module ThomsonScattering_data
