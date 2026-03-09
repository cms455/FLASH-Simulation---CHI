!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/detectorFile2Spectrum/ThomsonScattering_data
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
!!  Minimal varsion of data module for ThomsonScattering
!!  ----------------------------------------------------
!!   
!!   Legend: (P) means data that is set as (P)arameters
!!           (G) means data that is (G)et from other units (driver, physical constants, etc ...)
!!           (R) means data that is supplied as input through (R)untime parameters
!!           (.U) (added) means UNUSED in the currently implemented Simple method
!!           (C) means data that is (C)alculated internally by the Thomson scattering code
!!           (L) means data that is (L)oaded from external tables
!!
!!           Nele = electron number density ?
!!           Tele = electron temperature
!!
!!   thsc_Avogadro                    (G) : Avogadro's constant (local copy)
!!   thsc_badTiltingAxis              (P) : An internal criterion for having chosen a wrong tilting axis
!!   thsc_baseName                    (R) : The simulation base name
!!   thsc_beams                     (R,C) : An array of special type, containing all the beams info (see below)
!!   thsc_beamsAreSetup               (C) : Logical indicator showing if the beams have been set up
!!   thsc_Boltzmann                   (G) : Boltzmann's constant (local copy)
!!   thsc_cellBfield                  (CU) : Holds the magnetic field (x,y,z)-components for all cells within a block
!!   thsc_cellBoundary                (CU) : Holds the boundary indicators for all cells within a block
!!   thsc_cellCurlBfield              (CU) : Holds the magnetic curl field (x,y,z)-components for all cells within a block
!!   thsc_cellEdges[X,Y,Z]            (CU) : Holds the edge (x,y,z)-coordinates for all cells within a block
!!   thsc_cellEfield                  (CU) : Holds the electric field (x,y,z)-components for all cells within a block
!!   thsc_cellStepTolerance           (RU) : The allowed cell fractional error (units = cell edge) for a proton path step
!!   thsc_cellWallThickness           (CU) : The cells for each block are treated as having this wall thickness
!!   thsc_cellWallThicknessFactor     (RU) : This factor x the smallest cell edge gives the final cell wall thickness
!!   thsc_computeSpectra              (R) : Whether to compute (and write) scattered light spectra
!!   thsc_degrees2rad                 (P) : Angular conversion factor from degrees -> rad
!!   thsc_detectorDGwriteFormat       (R) : Format string for writing out diagnostic variables to detector file(s)
!!   thsc_detectorFileNameTimeStamp   (R) : If true (default), a time stamp is added to each detector file name
!!   thsc_spectrumFileNameTimeStamp   (R) : If true (default), a time stamp is added to each detector file name
!!   thsc_detectorFileAllowOverwrite  (R) : If false (default), attempts to rewrite an existing detector file cause an error
!!   thsc_spectrumFileAllowOverwrite  (R) : If false (default), attempts to rewrite an existing detector file cause an error
!!   thsc_detectorWriteAnglesInDeg    (R) : If true, write out angles in degrees, otherwise use radians
!!   thsc_detectorWriteTempInKeV      (R) : If true, write out electron and ion temperatures in keV, otherwise use kelvin
!!   thsc_detectorFilesID             (C) : Holds the detector files ID number
!!   thsc_spectrumFilesID             (C) : Holds the detector files ID number
!!   thsc_detectorLNwriteFormat       (C) : Format string for writing out a data line to detector file(s)
!!   thsc_spectrumLNwriteFormat       (P) : Format string for writing out a data line to spectrum file(s)
!!   thsc_detectorsAreSetup           (C) : Logical indicator showing if the proton detectors have been set up
!!   thsc_detectorXYwriteFormat       (R) : Format string for writing out the first items to detector file(s)
!!   thsc_domainErrorMargin[X,Y,Z]    (C) : Computational error margins for domain x,y,z boundaries
!!   thsc_domainTolerance             (P) : Relative accuracy for computing the domain error margins
!!   thsc_globalComm                  (C) : Global MPI communicator
!!   thsc_globalMe                    (C) : Rank of global processor
!!   thsc_globalNumProcs              (C) : Number of processors of the global communicator
!!   thsc_gridGeometry                (C) : Handle to identify the geometrical setup of the calculation
!!   thsc_idWT                        (L) : The table of imaginary derivative W function values
!!   thsc_infinitePower               (C) : The infinite power value
!!   thsc_infiniteTime                (C) : The infinite time value
!!   thsc_Joule2erg                   (P) : Energy conversion factor from Joule -> erg
!!   thsc_largestPositiveInteger      (C) : The largest positive integer representable on the current run
!!   thsc_largestPositiveReal         (C) : The largest positive real number representable on the current run
!!   thsc_3Din2D                      (R) : If true, it activates 3D in 2D ray tracing
!!   thsc_3Din2DwedgeAngle            (RU) : The angle (degress, < 180) of the wedge for 3D in 2D ray tracing
!!   thsc_3Din2DwedgeCosine           (CU) : The cosine of the 3D in 2D ray tracing wedge angle
!!   thsc_3Din2DwedgeSine             (CU) : The sine of the 3D in 2D ray tracing wedge angle
!!   thsc_3Din2DwedgeSlope            (CU) : The slope m in y = mx, defining the wedge sides for 3D in 2D ray tracing
!!   thsc_maxPulseSections            (R) : Maximum number of [time|power] sections per pulse
!!   thsc_meshComm                    (C) : Mesh MPI communicator
!!   thsc_meshMe                      (C) : Rank of mesh processor
!!   thsc_meshNumProcs                (C) : Number of processors of the mesh communicator
!!   thsc_MeV2erg                     (P) : Energy conversion factor from MeV -> erg
!!   thsc_microns2cm                  (P) : Length conversion factor from microns -> cm
!!   thsc_mpiDetectedRayType         (C) : Detected ray type structure for mpi communications
!!   thsc_normalizedTolerance         (P) : Maximum allowed deviation from 1.0 for normalization on unit vectors
!!   thsc_notSetInteger               (C) : Extreme value (-huge) used for initializing integers
!!   thsc_notSetReal                  (C) : Extreme value (-huge) used for initializing reals
!!   thsc_numberOfBeams               (R) : Number of beams to set up the Thomson scattering environment
!!   thsc_numberOfPulses              (R) : Number of different kinds of pulses to be used
!!   thsc_numberOfDetectors           (R) : Number of detectors to set up the Thomson scattering environment
!!   thsc_numberOfDiagnostics         (P) : Number of diagnostic variables optionally stored by the code
!!   thsc_orthogonalTolerance         (P) : Maximum allowed deviation from 0.0 for orthogonalization on unit vectors
!!   thsc_particleIndexCount          (C) : Number of particle indices to be used for particle block moving
!!   thsc_particleIndexList           (C) : List of particle indices to be used for particle block moving
!!   thsc_printBeams                  (R) : Logical keyword activating printing of beam data
!!   thsc_printDetectors              (R) : Logical keyword activating printing of detector data
!!   thsc_printMain                   (R) : Logical keyword activating printing of main data
!!   thsc_printPulses                 (R) : Logical keyword activating printing of pulse data
!!   thsc_pulses                      (R) : An array of special type, containing all the pulses info (see below)
!!   thsc_pulsesAreSetup              (C) : Logical indicator showing if the pulses have been set up
!!   thsc_pulseNumberOfSections       (R) : Number of [time|power] sections for each pulse
!!   thsc_rdWT                        (L) : The table of real derivative W function values
!!   thsc_recalculateCellData         (R) : If true, the Thomson scattering calculates its own cell data for each block
!!   thsc_detectedRayBucketCount     (C) : Counts how many detected rays are currently in detected ray bucket
!!   thsc_detectedRayBucketSize      (R) : Bucket size for flushing out detected rays to disk
!!   thsc_detectedRayCount           (C) : Detected ray count on each processor at any stage of the calculation
!!   thsc_detectedRayCountOffsets    (C) : Detected ray count offsets info for master processor
!!   thsc_detectedRayCountProcs      (C) : Detected ray count for each processor info for master processor
!!   thsc_detectedRayDiagnostics     (R) : If true, calculates/records extra diagnostic values for the detected rays
!!   thsc_detectedRayRecordCount     (C) : Detected ray record count (currently 6: x,y,Jx,Kx,Ky,Kz) 
!!   thsc_detectedRays               (C) : Detected ray array to record rays on detector detected
!!   thsc_speedOfLight                (G) : Speed of light (local copy)
!!   thsc_speedOfLightInv             (C) : The inverse of the speed of light
!!   thsc_speedOfLightSquared         (C) : The square of the speed of light
!!   thsc_squareRoot4Pi               (C) : The square root of 4 pi (to convert FLASH magnetic B to Gauss units)
!!   thsc_tagStart                    (C) : Initial value for tags (always 0)
!!   thsc_threadThomsonSc             (R) : If true, it activates the threaded section of the implementation
!!   thsc_unitRoundoff                (C) : The machine epsilon. This + 1.0 is different from 1.0
!!   thsc_useThomsonScattering        (R) : Switch to turn on/off Thomson scattering at run time
!!   thsc_[x,y]Circle                 (C) : Will contain (x,y) pairs in a circle (beam target areas)
!!   thsc_[x,y,z|min,max]Domain       (R) : The domain bounding box
!!
!!
!!  Explanation of the entries for the rays, pulses, detected rays, beams, and detectors
!!  ------------------------------------------------------------------------------------
!!
!!   type pulseType:
!!
!!     pulsePower                (R) : The power of the pulse at the pulse time below
!!     pulseTime                 (R) : The pulse time in terms of simulation time
!!
!!   array thsc_detectedRays (index1 , index2):
!!
!!     index1                    (C) : Integer handle for the detected ray properties
!!     index2                    (C) : Detected ray counting index
!!
!!   type beamType:
!!
!!     crossSectionFunctionType  (R) : Function type to determine weights in the beams cross section
!!     dimensionality            (C) : Dimensionality of the beam
!!     distanceLens2Target       (C) : Will contain the distance from the lens to the target
!!     frequency                 (C) : Laser frequency of beam in Hz
!!     gaussianCenterMajor       (R) : The gaussian center location along the major semiaxis in cm
!!     gaussianCenterMinor       (R) : The gaussian center location along the minor semiaxis in cm
!!     gaussianExponent          (R) : The gaussian exponent for the beam cross section
!!     gaussianRadiusMajor       (R) : The gaussian radius (e-folding length) along the major semiaxis in cm
!!     gaussianRadiusMinor       (R) : The gaussian radius (e-folding length) along the minor semiaxis in cm
!!     gridDelta1stDim         (R,C) : The tic spacing along the 1st grid dimension
!!     gridDelta2ndDim         (R,C) : The tic spacing along the 2nd grid dimension
!!     gridFirstTic1stDim        (C) : The 1st tic position along the 1st grid dimension
!!     gridFirstTic2ndDim        (C) : The 1st tic position along the 2nd grid dimension
!!     gridnTics1stDim         (R,C) : The # of tic (ray) positions along the 1st grid dimension
!!     gridnTics2ndDim         (R,C) : The # of tic (ray) positions along the 2nd grid dimension
!!     gridType                  (R) : The type of beam cross section
!!     gridWeight                (C-?) : The beam grid weight (sum of grid point weights)
!!     lensSemiAxisMajor         (R) : Length of major lens semiaxis of the beam in cm
!!     lensSemiAxisMinor         (C) : Length of minor lens semiaxis of the beam in cm
!!     lensX                     (R) : Lens center x-coordinate
!!     lensY                     (R) : Lens center y-coordinate
!!     lensZ                     (R) : Lens center z-coordinate
!!     numberOfRays              (R) : Number of rays in beam (can be overwritten in 3D case)
!!     pulseNumber               (R) : Pulse ID number, characterizing beam power in time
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
!!     targetSemiAxisMajor       (R) : Length of major target semiaxis of the beam in cm
!!     targetSemiAxisMinor       (R) : Length of minor target semiaxis of the beam in cm
!!     targetX                   (R) : Target center x-coordinate
!!     targetY                   (R) : Target center y-coordinate
!!     targetZ                   (R) : Target center z-coordinate
!!     axisUnit1X                (C) : 1st axis unit vector x-component
!!     axisUnit1Y                (C) : 1st axis unit vector y-component
!!     axisUnit1Z                (C) : 1st axis unit vector z-component
!!     axisUnit2X                (C) : 2nd axis unit vector x-component
!!     axisUnit2Y                (C) : 2nd axis unit vector y-component
!!     axisUnit2Z                (C) : 2nd axis unit vector z-component
!!     axisUnit3X                (C) : 3rd axis unit vector x-component
!!     axisUnit3Y                (C) : 3rd axis unit vector y-component
!!     axisUnit3Z                (C) : 3rd axis unit vector z-component
!!     wavelength                (R) : Laser wavelength of beam in cm
!!     detector                  (R) : Target detector nr of the beam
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
!!     distance2Target           (C) : distance from detector center to target
!!     normalX                   (C) : detector normal vector x-coordinate
!!     normalY                   (C) : detector normal vector y-coordinate
!!     normalZ                   (C) : detector normal vector z-coordinate
!!     targetRadius              (R) : Length of detector target radius
!!     apertureAngle           (R,C) : conical aperture angle of the detector (calculated from detector target radius, if not set)
!!
!!***

Module ThomsonScattering_data

  implicit none

#include "constants.h"
#include "ThomsonScattering.h"

#ifdef FLASH_GRID_PARTICLES
# include "GridParticles.h"
#endif

  character (len = MAX_STRING_LENGTH), save :: thsc_baseName
  character (len = 10               ), save :: thsc_detectorDGwriteFormat
  character (len = 66               ), save :: thsc_detectorLNwriteFormat
  character (len = 10               ), save :: thsc_detectorXYwriteFormat
  character (len = 21               ), save :: thsc_detectorCompwriteFormat = '(0P,F8.3,F8.3,F6.3:X)'
  character (len = 64           ),parameter :: thsc_spectrumLNwriteFormat = '(1P,G18.8,G18.8)'

  logical, save :: thsc_3Din2D
  logical, save :: thsc_beamsAreSetup     = .false.
  logical, save :: thsc_computeSpectra
  logical, save :: thsc_detectorFileNameTimeStamp
  logical, save :: thsc_detectorFileAllowOverwrite = .false.
  logical, save :: thsc_spectrumFileNameTimeStamp
  logical, save :: thsc_spectrumFileAllowOverwrite = .false.
  logical, save :: thsc_detectorWriteAnglesInDeg = .TRUE.
  logical, save :: thsc_detectorWriteTempInKeV = .TRUE.
  logical, save :: thsc_detectorsAreSetup = .false.
  logical, save :: thsc_ignoreElectricalField
  logical, save :: thsc_printBeams
  logical, save :: thsc_printDetectors
  logical, save :: thsc_printMain
  logical, save :: thsc_printPulses
  logical, save :: thsc_pulsesAreSetup      = .false.
  logical, save :: thsc_recalculateCellData
  logical, save :: thsc_detectedRayDiagnostics
  logical, save :: thsc_threadThomsonSc
  logical, save :: thsc_useThomsonScattering

  integer, save :: thsc_currentStepNumber
  integer, save :: thsc_globalComm
  integer, save :: thsc_globalMe
  integer, save :: thsc_globalNumProcs
  integer, save :: thsc_gridGeometry
  integer, save :: thsc_largestPositiveInteger
  integer, save :: thsc_maxRayCount
  integer, save :: thsc_meshComm
  integer, save :: thsc_meshMe
  integer, save :: thsc_meshNumProcs
  integer, save :: thsc_mpiDetectedRayType
  integer, save :: thsc_notSetInteger
  integer, save :: thsc_numberOfBeams
  integer, save :: thsc_numberOfPulses
  integer, save :: thsc_numberOfDetectors
  integer, save :: thsc_particleIndexCount
  integer, save :: thsc_rayCount
#ifdef FLASH_MULTISPECIES
# if (MS_MAXELEMS > NSPECIES)
  integer, save :: thsc_detectorAttrCountFull = DETECTOR_ATTRCOUNT0 + 3*(MS_MAXELEMS)
# else
  integer, save :: thsc_detectorAttrCountFull = DETECTOR_ATTRCOUNT0 + 3*(NSPECIES)
# endif
#else
  integer, save :: thsc_detectorAttrCountFull = DETECTOR_ATTRCOUNT0 + 3
#endif
  integer, save :: thsc_detectedRayBucketSize
  integer, save :: thsc_detectedRayCount
  integer, save :: thsc_detectedRayRecordCount
  integer, save :: thsc_tagStart = 0
  integer, save :: thsc_nSubZonesI,thsc_nSubZonesJ,thsc_nSubZonesK

#ifdef FLASH_GRID_PARTICLES
  integer, save :: thsc_particleIndexList (1:GRPT_ALL)
#endif

  real,    save :: thsc_Avogadro
  real,    save :: thsc_Boltzmann
!  real,    save :: thsc_cellStepTolerance
!  real,    save :: thsc_cellWallThickness
!  real,    save :: thsc_cellWallThicknessFactor
  real,    save :: thsc_domainErrorMarginX
  real,    save :: thsc_domainErrorMarginY
  real,    save :: thsc_domainErrorMarginZ
  real,    save :: thsc_infiniteTime
  real,    save :: thsc_infiniteSpeed
  real,    save :: thsc_largestPositiveReal
!  real,    save :: thsc_3Din2DwedgeAngle
!  real,    save :: thsc_3Din2DwedgeCosine
!  real,    save :: thsc_3Din2DwedgeSine
!  real,    save :: thsc_3Din2DwedgeSlope
  real,    save :: thsc_notSetReal
  real,    save :: thsc_speedOfLight
  real,    save :: thsc_speedOfLightInv
  real,    save :: thsc_speedOfLightSquared
  real,    save :: thsc_squareRoot4Pi
  real,    save :: thsc_unitRoundoff
  real,    save :: thsc_xmaxDomain
  real,    save :: thsc_xminDomain
  real,    save :: thsc_ymaxDomain
  real,    save :: thsc_yminDomain
  real,    save :: thsc_zmaxDomain
  real,    save :: thsc_zminDomain

  integer, parameter :: thsc_numberOfDiagnostics = 13 ! 3 scattering cell coordinates, 3 beam coords, cell volume, attenuation factor,dphi,2*Far.rot., atten2,dphiout

  real,    parameter :: thsc_badTiltingAxis      = 1.e-4
  real,    parameter :: thsc_degrees2rad         = 1.74532925199433e-2
  real,    parameter :: thsc_rad2degrees         = 180.0/PI
  real,    parameter :: thsc_domainTolerance     = 1.e-12
  real,    parameter :: thsc_Joule2erg           = 1.e+7
  real,    parameter :: thsc_MeV2erg             = 1.6021766208e-6
  real,    parameter :: thsc_microns2cm          = 1.e-4
  real,    save      :: thsc_kelvin2keV          = 1.0 / 11604.5221E3
  real,    parameter :: thsc_normalizedTolerance = 1.e-10
  real,    parameter :: thsc_orthogonalTolerance = 1.e-10
  ! Note the following constants are in particular units, not subject to RP pc_unitsBase.
  real,    parameter :: thsc_electronRadius      = 2.8179403267e-13         ! classical electron radius in cm
  real,    parameter :: thsc_unitCharge          = 1.6021766208e-19         ! electron charge in C
  real,    parameter :: thsc_speedOfLightPar     = 2.99792458e10      ! velocity of light in cm/s
  real,    parameter :: thsc_esqOverMe           = thsc_speedOfLightPar*thsc_speedOfLightPar &
                                                    * thsc_electronRadius   ! sq of the electron charge in KeV-cm, divided by Me
  real,    parameter :: thsc_thomsonConstants    = sqrt (4*PI*thsc_esqOverMe)   ! useful constant factor

  type beamType
    character (len = BEAM_STRINGLENGTH) :: crossSectionFunctionType
    integer             :: dimensionality
    real                :: distanceLens2Target
    real                :: frequency
    real                :: gaussianCenterMajor
    real                :: gaussianCenterMinor
    real                :: gaussianExponent
    real                :: gaussianRadiusMajor
    real                :: gaussianRadiusMinor
    real                :: gridDelta1stDim
    real                :: gridDelta2ndDim
    real                :: gridFirstTic1stDim
    real                :: gridFirstTic2ndDim
    integer             :: gridnTics1stDim
    integer             :: gridnTics2ndDim
    character (len = BEAM_STRINGLENGTH) :: gridType
    real                :: gridWeight !remove?
    real                :: lensSemiAxisMajor
    real                :: lensSemiAxisMinor
    real                :: lensX
    real                :: lensY
    real                :: lensZ
    integer             :: numberOfRays
    integer             :: pulseNumber
    real                :: pulseStartingTime
    real                :: pulseEndingTime
    real                :: semiAxisMajorTorsionAngle
    character (len = 1) :: semiAxisMajorTorsionAxis
    real                :: semiAxisUnitMajorX
    real                :: semiAxisUnitMajorY
    real                :: semiAxisUnitMajorZ
    real                :: semiAxisUnitMinorX
    real                :: semiAxisUnitMinorY
    real                :: semiAxisUnitMinorZ
    real                :: target2LensMagnification
    real                :: targetSemiAxisMajor
    real                :: targetSemiAxisMinor
    real                :: targetX
    real                :: targetY
    real                :: targetZ
    real                :: axisUnit1X
    real                :: axisUnit1Y
    real                :: axisUnit1Z
    real                :: axisUnit2X
    real                :: axisUnit2Y
    real                :: axisUnit2Z
    real                :: axisUnit3X
    real                :: axisUnit3Y
    real                :: axisUnit3Z
    real                                 :: wavelength
    integer             :: detector
  end type beamType

  type pulseType
    real      :: pulsePower
    real      :: pulseTime
  end type pulseType

  type detectorType
    real                :: axisUnit3X
    real                :: axisUnit3Y
    real                :: axisUnit3Z
    real                :: centerX
    real                :: centerY
    real                :: centerZ
    real                :: distance2Target
    real                :: targetX
    real                :: targetY
    real                :: targetZ
    real                :: targetRadius
    real                :: apertureAngle
    real                :: dOmega ! Which part of the full sphere of directions does the detector cover?  In sr
    real                :: omgL             !probe laser frequency in rad/s
    real                :: omgsMin, omgsMax !compute from LamsMin, LamsMax
    real                :: udrift           !electron drift velocity assumed in k direction
    real                :: gamma            !angle of electron drift velocity with k direction
    real                :: dphi             !polarization angle assumed for probe beam (use 45 deg for unpolarized)
    real                :: LamsMin          !minimum scattered wavelength (nm)
    real                :: LamsMax          !maximum scattered wavelength (nm)
    integer             :: npts             !number of scattered frequency points
    real, pointer       :: omgs(:)
  end type detectorType

  real, save :: thsc_idWT (1:2001)
  real, save :: thsc_rdWT (1:2001)

  type (beamType),     save, allocatable :: thsc_beams                    (:)
!!$  real,                save, allocatable :: thsc_cellEdgesX               (:)
!!$  real,                save, allocatable :: thsc_cellEdgesY               (:)
!!$  real,                save, allocatable :: thsc_cellEdgesZ               (:)
  integer,             save, allocatable :: thsc_detectorFilesID          (:)
  integer,             save, allocatable :: thsc_spectrumFilesID          (:)
  type (detectorType), save, allocatable :: thsc_detectors                (:)
  integer,             save, allocatable :: thsc_detectedRayBucketCount  (:)   ! only for master processor
  integer,             save, allocatable :: thsc_detectedRayCountOffsets (:)   ! only for master processor
  integer,             save, allocatable :: thsc_detectedRayCountProcs   (:)   ! only for master processor
  integer,             save, allocatable :: thsc_pulseNumberOfSections    (:)

  type (pulseType),    save, allocatable :: thsc_pulses                   (:,:)
  real,                save, allocatable :: thsc_detectedRays            (:,:)

!!$  real,                save, allocatable :: thsc_cellBoundary             (:,:,:)
  real,                save, allocatable :: thsc_detectedRayBuckets      (:,:,:) ! (properties, count, detector)

!  real,                save, allocatable :: thsc_cellBfield               (:,:,:,:)
!  real,                save, allocatable :: thsc_cellCurlBfield           (:,:,:,:)
!  real,                save, allocatable :: thsc_cellEfield               (:,:,:,:)

contains
  logical function thsc_detectorDetectsBeam(detector, ibeam)
    implicit none
    integer, intent(in) :: detector, ibeam

    if (thsc_beams(ibeam) % detector  ==  detector) then
       thsc_detectorDetectsBeam = .TRUE.
    else
       thsc_detectorDetectsBeam = .TRUE.
    end if
  end function thsc_detectorDetectsBeam
end Module ThomsonScattering_data
