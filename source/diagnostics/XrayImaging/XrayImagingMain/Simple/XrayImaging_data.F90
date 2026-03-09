!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayImaging_data
!!
!! NAME
!!
!!  XrayImaging_data
!!
!! SYNOPSIS
!!
!!  use XrayImaging_data
!!  
!! DESCRIPTION
!!
!!  Data module for XrayImaging
!!  -----------------------------
!!   
!!   Legend: (P) means data that is set as (P)arameters
!!           (G) means data that is (G)et from other units (driver, physical constants, etc ...)
!!           (R) means data that is supplied as input through (R)untime parameters
!!           (C) means data that is (C)alculated internally by the X-ray imaging code
!!
!!   xray_3Din2D                      (R) : If true, it activates 3D in 2D X-ray imaging
!!   xray_atomName                    (C) : Name of atomic elements
!!   xray_atomWeight                  (C) : Atomic weight of atomic elements
!!   xray_Avogadro                    (G) : Avogadro's constant (local copy)
!!   xray_badTiltingAxis              (P) : An internal criterion for having chosen a wrong tilting axis
!!   xray_baseName                    (R) : The simulation base name
!!   xray_Boltzmann                   (G) : Boltzmann's constant (local copy)
!!   xray_cellAttenuationCoeffs       (C) : Holds the attenuation coefficients (in cm^-1) for all cells in a block
!!   xray_cellBoundary                (C) : Holds the boundary indicators for all cells in a block
!!   xray_cellEdges[X,Y,Z]            (C) : Holds the edge (x,y,z)-coordinates for all cells in a block
!!   xray_cellWallThickness           (C) : The cells for each block are treated as having this wall thickness
!!   xray_cellWallThicknessFactor     (R) : This factor x the smallest cell edge gives the final cell wall thickness
!!   xray_degrees2rad                 (P) : Angular conversion factor from degrees -> rad
!!   xray_detectorDGwriteFormat       (R) : Format string for writing out diagnostic variables to detector file(s)
!!   xray_detectorFileNameTimeStamp   (R) : If true (default), a time stamp is added to each detector file name
!!   xray_detectorFilesID             (C) : Holds the detector files ID number
!!   xray_detectorFilesName           (C) : Will hold the detector files name
!!   xray_detectorLNwriteFormat       (C) : Format string for writing out a data line to detector file(s)
!!   xray_detectors                   (C) : X-ray detectors array containing detector(s) info
!!   xray_detectorsAreSetup           (C) : Logical indicator showing if the X-ray detectors have been set up
!!   xray_detectorsBatchNr            (C) : Detector X-ray batch number to be currently processed
!!   xray_detectorXYwriteFormat       (R) : Format string to write X-ray (x,y) pairs to detector file(s)
!!   xray_domain[X,Y,Z|min,max]       (R) : The domain bounding box
!!   xray_globalComm                  (C) : Global MPI communicator
!!   xray_globalMe                    (C) : Rank of global processor
!!   xray_globalNumProcs              (C) : Number of processors of the global communicator
!!   xray_globalScreenXrayCount       (C) : Global screen X-ray count at any stage of the calculation
!!   xray_gridGeometry                (C) : Handle to identify the geometrical setup of the calculation
!!   xray_Joule2erg                   (P) : Energy conversion factor from Joule -> erg
!!   xray_largestPositiveInteger      (C) : The largest positive integer representable on the current run
!!   xray_largestPositiveReal         (C) : The largest positive real number representable on the current run
!!   xray_maxAttenuation              (C) : Maximum exponent attenuation coefficient (exp^[-amax] is considered = 0)
!!   xray_maxXrayCount                (R) : Maximum number of X-rays and screen X-rays per processor expected
!!   xray_meshComm                    (C) : Mesh MPI communicator
!!   xray_meshMe                      (C) : Rank of mesh processor
!!   xray_meshNumProcs                (C) : Number of processors of the mesh communicator
!!   xray_MeV2erg                     (P) : Energy conversion factor from MeV -> erg
!!   xray_microns2cm                  (P) : Length conversion factor from microns -> cm
!!   xray_monitorFileName             (C) : File name for monitoring X-ray imaging progress (useful for master only)
!!   xray_monitorFileUnit             (C) : File unit # for monitoring X-ray imaging progress (useful for master only)
!!   xray_mpiScreenXrayType           (C) : Screen X-ray type structure for mpi communications
!!   xray_normalizedTolerance         (P) : Maximum allowed deviation from 1.0 for normalization on unit vectors
!!   xray_notSetInteger               (C) : Extreme value (-huge) used for initializing integers
!!   xray_notSetReal                  (C) : Extreme value (-huge) used for initializing reals
!!   xray_numberOfDetectors           (R) : Number of detectors to set up the X-ray imaging environment
!!   xray_numberOfDiagnostics         (P) : Number of diagnostic variables currently evaluated by the code
!!   xray_orthogonalTolerance         (P) : Maximum allowed deviation from 0.0 for orthogonalization on unit vectors
!!   xray_particleIndexCount          (C) : Number of particle indices to be used for particle block moving
!!   xray_particleIndexList           (C) : List of particle indices to be used for particle block moving
!!   xray_printDetectors              (R) : Logical keyword activating printing of detector data
!!   xray_printMain                   (R) : Logical keyword activating printing of main data
!!   xray_printSpecies                (R) : Logical keyword activating printing of species data
!!   xray_printXrays                  (R) : Logical keyword activating printing of X-ray data
!!   xray_recalculateCellData         (R) : If true, the X-ray imaging calculates its own cell data for each block
!!   xray_screenXrayBucketCount       (C) : Counts how many screen X-rays are currently in each screen X-ray bucket
!!   xray_screenXrayBuckets           (C) : Screen X-ray buckets (:,:,:) -> (properties, count, detector)
!!   xray_screenXrayBucketSize        (R) : Bucket size for flushing out screen X-rays to disk
!!   xray_screenXrayCount             (C) : Screen X-ray count on each processor at any stage of the calculation
!!   xray_screenXrayCountOffsets      (C) : Screen X-ray count offsets info for master processor
!!   xray_screenXrayCountProcs        (C) : Screen X-ray count for each processor info for master processor
!!   xray_screenXrays                 (C) : Screen X-ray array to record X-rays on detector screen
!!   xray_speciesAtomicAvalues        (G) : Real array (j,i) containing j-th atomic A value for i-th species
!!   xray_speciesAtomicMFractions     (G) : Real array (j,i) containing j-th atomic mass fraction for i-th species
!!   xray_speciesAtomicNFractions     (G) : Real array (j,i) containing j-th atomic number fraction for i-th species
!!   xray_speciesAtomicZvalues        (G) : Integer array (j,i) containing j-th atomic Z value for i-th species
!!   xray_speciesColdOpacities        (C) : Real array (i,d) containing i-th species cold opacity for d-th detector
!!   xray_speciesMaxAtoms             (C) : Maximum number of atoms per species
!!   xray_speciesNumberOfAtoms        (G) : Number of atoms for each species
!!   xray_speciesNumberOfSpecies      (G) : Total number of species for current simulation (copied from Flash.h)
!!   xray_tagMax                      (C) : The current maximum X-ray tag value at any stage of the calculation
!!   xray_threadXrayTrace             (R) : If true, it activates the threaded section of the X-ray tracing
!!   xray_timeSimulation              (G) : Current simulation time (local copy)
!!   xray_totalAtomicElements         (P) : The total number of atomic elements that can be handled
!!   xray_totalXrays                  (C) : The total number of X-rays that are considered
!!   xray_unitRoundoff                (C) : The machine epsilon. This + 1.0 is different from 1.0
!!   xray_useXrayImaging              (R) : Switch to turn on/off X-ray imaging at run time
!!   xray_XrayBlockID                 (C) : All different X-ray block ID's on a processor
!!   xray_XrayBlockIDCount            (C) : Number of different X-ray block ID's on a processor
!!   xray_XrayCount                   (C) : Xray count on each processor at any stage of the calculation
!!   xray_XrayDeterminism             (R) : If true, Grid Unit will use the Sieve Algorithm to move X-ray particles
!!   xray_XrayNumberBlockID           (C) : Number of X-rays for each X-ray block ID on a processor
!!   xray_Xrays                       (C) : X-ray array containing X-rays info
!!   xray_XraysAttenuation            (C) : Array that will hold the sum of the exponent attenuations for each X-ray
!!   xray_XraysBatchDetector          (C) : Will hold the detector ID for the current X-ray batch
!!
!!
!!  Explanation of the entries for the X-rays, screen X-rays and detectors
!!  -------------------------------------------------------------------------------
!!
!!   array xray_Xrays (index1 , index2):
!!
!!     index1                    (C) : Integer handle for the X-ray properties
!!     index2                    (C) : X-ray counting index
!!
!!   array xray_screenXrays (index1 , index2):
!!
!!     index1                    (C) : Integer handle for the screen X-ray properties
!!     index2                    (C) : Screen X-ray counting index
!!
!!   type detectorType:
!!
!!     alignWRTorigin            (R) : place detector screen such that normal vector aligns with X-ray origin
!!     centerX                   (R) : detector center x-coordinate
!!     centerY                   (R) : detector center y-coordinate
!!     centerZ                   (R) : detector center z-coordinate
!!     cornerLowerLeftX          (C) : x-coordinate lower  left corner ([-1,-1] direction axis X,Y unit vectors)
!!     cornerLowerLeftY          (C) : y-coordinate lower  left corner ([-1,-1] direction axis X,Y unit vectors)
!!     cornerLowerLeftZ          (C) : z-coordinate lower  left corner ([-1,-1] direction axis X,Y unit vectors)
!!     cornerLowerRightX         (C) : x-coordinate lower right corner ([+1,-1] direction axis X,Y unit vectors)
!!     cornerLowerRightY         (C) : y-coordinate lower right corner ([+1,-1] direction axis X,Y unit vectors)
!!     cornerLowerRightZ         (C) : z-coordinate lower right corner ([+1,-1] direction axis X,Y unit vectors)
!!     cornerUpperLeftX          (C) : x-coordinate upper  left corner ([-1,+1] direction axis X,Y unit vectors)
!!     cornerUpperLeftY          (C) : y-coordinate upper  left corner ([-1,+1] direction axis X,Y unit vectors)
!!     cornerUpperLeftZ          (C) : z-coordinate upper  left corner ([-1,+1] direction axis X,Y unit vectors)
!!     cornerUpperRightX         (C) : x-coordinate upper right corner ([+1,+1] direction axis X,Y unit vectors)
!!     cornerUpperRightY         (C) : y-coordinate upper right corner ([+1,+1] direction axis X,Y unit vectors)
!!     cornerUpperRightZ         (C) : z-coordinate upper right corner ([+1,+1] direction axis X,Y unit vectors)
!!     distance2Domain3DCenter   (C) : distance from detector center to the 3D domain center
!!     distance2XrayOrigin       (C) : distance from detector center to X-ray origin center
!!     energyLevelCount          (R) : the number of X-ray energy levels to be considered
!!     energyLevels              (R) : the X-ray energy levels (in eV)
!!     energyFractions           (R) : the X-ray energy fractions for each X-ray energy level (must add to 1)
!!     normalX                 (R,C) : detector normal vector x-coordinate (calculated, if aligned wrt origin)
!!     normalY                 (R,C) : detector normal vector y-coordinate (calculated, if aligned wrt origin)
!!     normalZ                 (R,C) : detector normal vector z-coordinate (calculated, if aligned wrt origin)
!!     originX                   (R) : X-ray origin center x-coordinate
!!     originY                   (R) : X-ray origin center y-coordinate
!!     originZ                   (R) : X-ray origin center z-coordinate
!!     perpendicularXrays        (R) : X-rays hit detector perpendicular on screen (opposite of normal vector)
!!     pixelWidth                (C) : square pixel width in unit of sidelength (is equal to 1/resolution)
!!     pixelIaxisX               (C) : detector i axis pixel vector x-component
!!     pixelIaxisY               (C) : detector i axis pixel vector y-component
!!     pixelIaxisZ               (C) : detector i axis pixel vector z-component
!!     pixelJaxisX               (C) : detector j axis pixel vector x-component
!!     pixelJaxisY               (C) : detector j axis pixel vector y-component
!!     pixelJaxisZ               (C) : detector j axis pixel vector z-component
!!     resolution                (R) : square detector resolution (number of pixels = resolution x resolution)
!!     sideLength                (R) : side length of the square detector (in cm)
!!     sideLengthHalf            (C) : half of the side length of the square detector
!!     sideLengthInv             (C) : inverse of the side length of the square detector
!!     sideTiltingAngle          (R) : side tilting angle from tilting axis (in degrees)
!!     sideTiltingAxis           (R) : global coordinate axis to be used for side tilting ('x','y' or 'z')
!!     time2record               (R) : If the simulation time >= time2record -> the detector records X-ray image
!!     unitIaxisX                (C) : detector i axis unit vector x-component
!!     unitIaxisY                (C) : detector i axis unit vector y-component
!!     unitIaxisZ                (C) : detector i axis unit vector z-component
!!     unitJaxisX                (C) : detector j axis unit vector x-component
!!     unitJaxisY                (C) : detector j axis unit vector y-component
!!     unitJaxisZ                (C) : detector j axis unit vector z-component
!!     unprocessedXrays          (C) : number of unprocessed X-rays
!!
!!***

Module XrayImaging_data

  implicit none

#include "constants.h"
#include "XrayImaging.h"
#include "Flash.h"

#ifdef FLASH_GRID_PARTICLES
# include "GridParticles.h"
#endif

  character (len = MAX_STRING_LENGTH), save :: xray_baseName
  character (len = 10               ), save :: xray_detectorDGwriteFormat
  character (len = 24               ), save :: xray_detectorLNwriteFormat
  character (len = 10               ), save :: xray_detectorXYwriteFormat
  character (len = MAX_STRING_LENGTH), save :: xray_monitorFileName

  logical, save :: xray_3Din2D
  logical, save :: xray_detectorFileNameTimeStamp
  logical, save :: xray_detectorsAreSetup = .false.
  logical, save :: xray_printDetectors
  logical, save :: xray_printMain
  logical, save :: xray_printSpecies
  logical, save :: xray_printXrays
  logical, save :: xray_recalculateCellData
  logical, save :: xray_threadXrayTrace
  logical, save :: xray_useXrayImaging
  logical, save :: xray_XrayDeterminism

  integer, save :: xray_currentStepNumber
  integer, save :: xray_detectorsBatchNr
  integer, save :: xray_globalComm
  integer, save :: xray_globalMe
  integer, save :: xray_globalNumProcs
  integer, save :: xray_globalScreenXrayCount
  integer, save :: xray_gridGeometry
  integer, save :: xray_largestPositiveInteger
  integer, save :: xray_maxXrayCount
  integer, save :: xray_meshComm
  integer, save :: xray_meshMe
  integer, save :: xray_meshNumProcs
  integer, save :: xray_monitorFileUnit
  integer, save :: xray_mpiScreenXrayType
  integer, save :: xray_notSetInteger
  integer, save :: xray_numberOfDetectors
  integer, save :: xray_particleIndexCount
  integer, save :: xray_screenXrayBucketSize
  integer, save :: xray_screenXrayCount
  integer, save :: xray_speciesMaxAtoms
  integer, save :: xray_speciesNumberOfSpecies
  integer, save :: xray_tagMax
  integer, save :: xray_totalXrays
  integer, save :: xray_XrayBlockIDCount
  integer, save :: xray_XrayCount
  integer, save :: xray_XraysBatchDetector

#ifdef FLASH_GRID_PARTICLES
  integer, save :: xray_particleIndexList (1:GRPT_ALL)
#endif

  real,    save :: xray_Avogadro
  real,    save :: xray_Boltzmann
  real,    save :: xray_cellWallThickness
  real,    save :: xray_cellWallThicknessFactor
  real,    save :: xray_domainXmax
  real,    save :: xray_domainXmin
  real,    save :: xray_domainYmax
  real,    save :: xray_domainYmin
  real,    save :: xray_domainZmax
  real,    save :: xray_domainZmin
  real,    save :: xray_largestPositiveReal
  real,    save :: xray_maxAttenuation
  real,    save :: xray_notSetReal
  real,    save :: xray_timeSimulation
  real,    save :: xray_unitRoundoff

  real,    parameter :: xray_badTiltingAxis      = 1.e-4
  real,    parameter :: xray_degrees2rad         = 1.74532925199433e-2
  real,    parameter :: xray_Joule2erg           = 1.e+7
  real,    parameter :: xray_MeV2erg             = 1.602176565e-6
  real,    parameter :: xray_microns2cm          = 1.e-4
  real,    parameter :: xray_normalizedTolerance = 1.e-10
  integer, parameter :: xray_numberOfDiagnostics = 1
  real,    parameter :: xray_orthogonalTolerance = 1.e-10
  integer, parameter :: xray_totalAtomicElements = 100

  type detectorType
    logical             :: alignWRTorigin
    real                :: centerX
    real                :: centerY
    real                :: centerZ
    real                :: cornerLowerLeftX
    real                :: cornerLowerLeftY
    real                :: cornerLowerLeftZ
    real                :: cornerLowerRightX
    real                :: cornerLowerRightY
    real                :: cornerLowerRightZ
    real                :: cornerUpperLeftX
    real                :: cornerUpperLeftY
    real                :: cornerUpperLeftZ
    real                :: cornerUpperRightX
    real                :: cornerUpperRightY
    real                :: cornerUpperRightZ
    real                :: distance2Domain3DCenter
    real                :: distance2XrayOrigin
    integer             :: energyLevelCount
    real                :: energyLevels    (1:XRAY_MAXENERGYLEVELS)
    real                :: energyFractions (1:XRAY_MAXENERGYLEVELS)
    real                :: normalX
    real                :: normalY
    real                :: normalZ
    real                :: originX
    real                :: originY
    real                :: originZ
    logical             :: perpendicularXrays
    real                :: pixelWidth
    real                :: pixelIaxisX
    real                :: pixelIaxisY
    real                :: pixelIaxisZ
    real                :: pixelJaxisX
    real                :: pixelJaxisY
    real                :: pixelJaxisZ
    integer             :: resolution
    real                :: sideLength
    real                :: sideLengthHalf
    real                :: sideLengthInv
    real                :: sideTiltingAngle
    character (len = 1) :: sideTiltingAxis
    real                :: time2record
    real                :: unitIaxisX
    real                :: unitIaxisY
    real                :: unitIaxisZ
    real                :: unitJaxisX
    real                :: unitJaxisY
    real                :: unitJaxisZ
    integer             :: unprocessedXrays
  end type detectorType

  character (len=12),                  save, allocatable :: xray_atomName                (:)
  real,                                save, allocatable :: xray_atomWeight              (:)
  real,                                save, allocatable :: xray_cellEdgesX              (:)
  real,                                save, allocatable :: xray_cellEdgesY              (:)
  real,                                save, allocatable :: xray_cellEdgesZ              (:)
  integer,                             save, allocatable :: xray_detectorFilesID         (:)
  character (len = MAX_STRING_LENGTH), save, allocatable :: xray_detectorFilesName       (:)
  type (detectorType),                 save, allocatable :: xray_detectors               (:)
  integer,                             save, allocatable :: xray_screenXrayBucketCount   (:) ! only master uses
  integer,                             save, allocatable :: xray_screenXrayCountOffsets  (:) ! only master uses
  integer,                             save, allocatable :: xray_screenXrayCountProcs    (:) ! only master uses
  integer,                             save, allocatable :: xray_speciesNumberOfAtoms    (:)
  integer,                             save, allocatable :: xray_XrayBlockID             (:)
  integer,                             save, allocatable :: xray_XrayNumberBlockID       (:)

  real,                                save, allocatable :: xray_screenXrays             (:,:)
  real,                                save, allocatable :: xray_speciesAtomicAvalues    (:,:)
  real,                                save, allocatable :: xray_speciesAtomicMFractions (:,:)
  real,                                save, allocatable :: xray_speciesAtomicNFractions (:,:)
  integer,                             save, allocatable :: xray_speciesAtomicZvalues    (:,:)
  real,                                save, allocatable :: xray_speciesColdOpacities    (:,:)
  real,                                save, allocatable :: xray_Xrays                   (:,:)

  real,                                save, allocatable :: xray_cellAttenuationCoeffs   (:,:,:)
  real,                                save, allocatable :: xray_cellBoundary            (:,:,:)
  real,                                save, allocatable :: xray_screenXrayBuckets       (:,:,:) ! only master uses

end Module XrayImaging_data
