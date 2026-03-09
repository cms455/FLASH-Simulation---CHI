!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/NoRayTracing/ThomsonScattering_init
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

  use thsc_interface,              ONLY : thsc_loadExternalData,   &
                                          thsc_printBeamsData,     &
                                          thsc_printDetectorsData, &
                                          thsc_printMainData,      &
                                          thsc_printPulsesData,    &
                                          thsc_setupBeams,         &
                                          thsc_setupPulses,        &
                                          thsc_setupDetectors,     &
                                          thsc_setupDetectedRays

#include "ThomsonScattering.h"
#include "Flash.h"
#include "constants.h"

  implicit none

  character (len = MAX_STRING_LENGTH) :: xyFormat, dgFormat, compFormat

  logical :: grid1D
  logical :: grid2D
  logical :: grid3D
  logical :: gridCartesian
  logical :: gridCylindrical
  logical :: gridSpherical
  logical :: gridPolar

  integer :: rpGeometry
  integer :: compComps          ! number of compositional components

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

  if(.not. thsc_useThomsonScattering) return
!
!
!     ...Get the needed external data.
!
!
  call Driver_getMype        (GLOBAL_COMM,                      thsc_globalMe                  )
  call Driver_getComm        (GLOBAL_COMM,                      thsc_globalComm                )
  call Driver_getNumProcs    (GLOBAL_COMM,                      thsc_globalNumProcs            )
  call Driver_getMype        (  MESH_COMM,                      thsc_meshMe                    )
  call Driver_getComm        (  MESH_COMM,                      thsc_meshComm                  )
  call Driver_getNumProcs    (  MESH_COMM,                      thsc_meshNumProcs              )

  call RuntimeParameters_get ("basenm",                         thsc_baseName                  )
  call RuntimeParameters_get ("thsc_3Din2D",                      thsc_3Din2D                    )
!  call RuntimeParameters_get ("thsc_3Din2DwedgeAngle",            thsc_3Din2DwedgeAngle          )
!  call RuntimeParameters_get ("thsc_cellStepTolerance",           thsc_cellStepTolerance         )
!  call RuntimeParameters_get ("thsc_cellWallThicknessFactor",     thsc_cellWallThicknessFactor   )
  call RuntimeParameters_get ("thsc_computeSpectra",              thsc_computeSpectra            )
  call RuntimeParameters_get ("thsc_detectorDGwriteFormat",       thsc_detectorDGwriteFormat     )
  call RuntimeParameters_get ("thsc_detectorFileNameTimeStamp",   thsc_detectorFileNameTimeStamp )
  call RuntimeParameters_get ("thsc_detectorFileAllowOverwrite",  thsc_detectorFileAllowOverwrite )
  call RuntimeParameters_get ("thsc_detectorFileIntervalStep",   thsc_detectorFileIntervalStep )
  call RuntimeParameters_get ("thsc_detectorFileIntervalTime",   thsc_detectorFileIntervalTime )
  call RuntimeParameters_get ("thsc_spectrumFileNameTimeStamp",   thsc_spectrumFileNameTimeStamp )
  call RuntimeParameters_get ("thsc_spectrumFileAllowOverwrite",  thsc_spectrumFileAllowOverwrite )
  call RuntimeParameters_get ("thsc_spectrumFileIntervalStep",   thsc_spectrumFileIntervalStep )
  call RuntimeParameters_get ("thsc_spectrumFileIntervalTime",   thsc_spectrumFileIntervalTime )
  call RuntimeParameters_get ("thsc_spectrumUseRelativityTerm",  thsc_spectrumUseRelativityTerm)
  call RuntimeParameters_get ("thsc_detectorWriteAnglesInDeg",    thsc_detectorWriteAnglesInDeg  )
  call RuntimeParameters_get ("thsc_detectorWriteTempInKeV",      thsc_detectorWriteTempInKeV    )
  call RuntimeParameters_get ("thsc_detectorXYwriteFormat",       thsc_detectorXYwriteFormat     )
  call RuntimeParameters_get ("thsc_ignoreElectricalField",       thsc_ignoreElectricalField     )
  call RuntimeParameters_get ("thsc_maxRayCount",              thsc_maxRayCount            )
  call RuntimeParameters_get ("thsc_numberOfBeams",               thsc_numberOfBeams             )
  call RuntimeParameters_get ("thsc_numberOfPulses",              thsc_numberOfPulses            )
  call RuntimeParameters_get ("thsc_numberOfDetectors",           thsc_numberOfDetectors         )
  call RuntimeParameters_get ("thsc_printBeams",                  thsc_printBeams                )
  call RuntimeParameters_get ("thsc_printDetectors",              thsc_printDetectors            )
  call RuntimeParameters_get ("thsc_printMain",                   thsc_printMain                 )
  call RuntimeParameters_get ("thsc_printPulses",                 thsc_printPulses               )
  call RuntimeParameters_get ("thsc_recalculateCellData",         thsc_recalculateCellData       )
  call RuntimeParameters_get ("thsc_detectedRayBucketSize",      thsc_detectedRayBucketSize    )
  call RuntimeParameters_get ("thsc_detectedRayDiagnostics",     thsc_detectedRayDiagnostics   )
  call RuntimeParameters_get ("thsc_nSubZonesI",                thsc_nSubZonesI                )
  call RuntimeParameters_get ("thsc_nSubZonesJ",                thsc_nSubZonesJ                )
  call RuntimeParameters_get ("thsc_nSubZonesK",                thsc_nSubZonesK                )
  call RuntimeParameters_get ("threadThomsonScBlockList",       thsc_threadThomsonScBlockList  )
  call RuntimeParameters_get ("threadThomsonScWithinBlock",     thsc_threadThomsonScWithinBlock)
  call RuntimeParameters_get ("xmin",                           thsc_xminDomain                )
  call RuntimeParameters_get ("xmax",                           thsc_xmaxDomain                )
  call RuntimeParameters_get ("ymin",                           thsc_yminDomain                )
  call RuntimeParameters_get ("ymax",                           thsc_ymaxDomain                )
  call RuntimeParameters_get ("zmin",                           thsc_zminDomain                )
  call RuntimeParameters_get ("zmax",                           thsc_zmaxDomain                )

  call PhysicalConstants_get ("Avogadro",                       thsc_Avogadro                  )
  call PhysicalConstants_get ("Boltzmann",                      thsc_Boltzmann                 )
  call PhysicalConstants_get ("speed of light",                 thsc_speedOfLight              )
  call PhysicalConstants_get ("electron charge",                thsc_electronCharge              )
  call PhysicalConstants_get ("electron mass",                  thsc_electronMass                )
  call PhysicalConstants_get ("electron mass",                  thsc_eMassInUAmu, unitMass="amu" )

  call thsc_loadExternalData ()
!
!
!     ...Check for problems.
!
!
  if (thsc_numberOfBeams < 1) then
      call Driver_abortFlash ("ThomsonScattering_init: No Thomson scattering beam defined!")
  end if

  if (thsc_numberOfBeams > THSC_MAXBEAMS) then
      call Logfile_stampMessage ("ThomsonScattering_init: ERROR")
      call Logfile_stampMessage ("# of beams > maximum # of beam runtime parameters!")
      call Logfile_stampMessage ("Not enough beam runtime parameters created.")
      call Logfile_stampMessage ("Increase the maximum number of beam runtime parameters")
      call Logfile_stampMessage ("using the thsc_maxBeams=<number of beams> setup option.")
      call Driver_abortFlash    ("ThomsonScattering_init: Not enough beam runtime parameters. See Log File!")
  end if

  if (thsc_numberOfDetectors < 1) then
      call Driver_abortFlash ("ThomsonScattering_init: No ray detector defined!")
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
!             domainErrorMarginX = (thsc_xmaxDomain - thsc_xminDomain) * thsc_domainTolerance
!
!             computational domain xmin  =  thsc_xminDomain - domainErrorMarginX
!             computational domain xmax  =  thsc_xminDomain + domainErrorMarginX
!
!
  call Grid_getMinCellSizes (minCellSizes)

  domainSizeX  = thsc_xmaxDomain - thsc_xminDomain
  domainSizeY  = thsc_ymaxDomain - thsc_yminDomain
  domainSizeZ  = thsc_zmaxDomain - thsc_zminDomain
  shortestEdge = minval (minCellSizes (1:NDIM))

  thsc_baseName               = adjustl (thsc_baseName)                           ! to get ready to use 'trim'
!  thsc_cellWallThickness      = shortestEdge * thsc_cellWallThicknessFactor       ! in cm
  thsc_domainErrorMarginX     = domainSizeX  * thsc_domainTolerance               ! in cm
  thsc_domainErrorMarginY     = domainSizeY  * thsc_domainTolerance               ! in cm
  thsc_domainErrorMarginZ     = domainSizeZ  * thsc_domainTolerance               ! in cm
  thsc_infiniteTime           = huge (1.0)                                      ! in s
  thsc_infiniteSpeed          = huge (1.0)                                      ! in cm/s
  thsc_largestPositiveInteger = huge (1)                                        ! no units
  thsc_largestPositiveReal    = huge (1.0)                                      ! no units
  thsc_notSetInteger          = - huge (1)                                      ! no units
  thsc_notSetReal             = - huge (1.0)                                    ! no units
  thsc_speedOfLightInv        = 1.0 / thsc_speedOfLight                           ! in s/cm
  thsc_speedOfLightSquared    = thsc_speedOfLight * thsc_speedOfLight               ! in cm^2/s^2
  thsc_squareRoot4Pi          = sqrt (4.0 * PI)                                 ! no units
  thsc_unitRoundoff           = epsilon (1.0)                                   ! no units

!!$  if (thsc_3Din2D) then
!!$      thsc_3Din2DwedgeAngle  = thsc_3Din2DwedgeAngle * thsc_degrees2rad        ! convert to radians
!!$      thsc_3Din2DwedgeCosine = cos (thsc_3Din2DwedgeAngle)                   ! no units
!!$      thsc_3Din2DwedgeSine   = sin (thsc_3Din2DwedgeAngle)                   ! no units
!!$      thsc_3Din2DwedgeSlope  = tan (thsc_3Din2DwedgeAngle * 0.5)             ! no units
!!$  end if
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
!    ...Catch an inconsistent geometry with respect to 3D in 2D ray tracing.
!       Is the wedge opening angle set?
!
!
  if (thsc_gridGeometry == GRID_2DCYLINDRICAL .and. .not.thsc_3Din2D) then
      call Driver_abortFlash ('[ThomsonScattering_init] ERROR: Pure 2D cylindrical grid geometry not allowed')
  end if

  if (thsc_3Din2D) then

      if (thsc_gridGeometry /= GRID_2DCYLINDRICAL) then
          call Driver_abortFlash ('[ThomsonScattering_init] ERROR: Bad 3D in 2D grid geometry')
      end if

!!$      if (thsc_3Din2DwedgeAngle <= 0.0 .or. thsc_3Din2DwedgeAngle >= 180.0) then
!!$          call Driver_abortFlash ('[ThomsonScattering_init] ERROR: Bad wedge angle for 3D in 2D tracing')
!!$      end if

  end if
!
!
!     ...Set up the pulses, beams, detectors, and the ray arrays from input file.
!        Setup of detectors must be after the beams, since detectors might
!        be aligned along specific beams.
!
!
  call thsc_setupPulses        ()
  call thsc_setupBeams         ()
  call thsc_setupDetectors     ()
  call thsc_setupDetectedRays ()
!
!
!     ...Prepare the format for writing lines of data to the detector(s). Set the detected
!        ray counter to zero. Since the detected rays accumulate with possible calls
!        to the Thomson scattering routine during a simulation, this has to be set here.
!        Allocate the needed arrays on the master processor to be used for flushing detected
!        rays to disk.
!
!
#ifdef FLASH_MULTISPECIES
# if (MS_MAXELEMS > NSPECIES)
  compComps = MS_MAXELEMS
  thsc_detectorAttrCountFull = DETECTOR_ATTRCOUNT0 + 3*(MS_MAXELEMS)
# else
  compComps = NSPECIES
  thsc_detectorAttrCountFull = DETECTOR_ATTRCOUNT0 + 3*(NSPECIES)
# endif
#else
  compComps = 1
  thsc_detectorAttrCountFull = DETECTOR_ATTRCOUNT0 + 3
#endif

  write (xyFormat,'(i3,a,",0P2F4.0,X")') DETECTOR_ATTRCOUNT, thsc_detectorXYwriteFormat
  write (compFormat,'(i3,a)') compComps, thsc_detectorCompwriteFormat
  write (dgFormat,'(i2,a)') thsc_numberOfDiagnostics, thsc_detectorDGwriteFormat

  thsc_detectedRayCount = 0

  if (thsc_detectedRayDiagnostics) then
      thsc_detectorLNwriteFormat   = "((" // trim (xyFormat) // "," // trim (dgFormat) // "," // trim (compFormat) // ")"
      thsc_detectorLNwriteFormat   = trim (thsc_detectorLNwriteFormat) // ')'
      thsc_detectedRayRecordCount = thsc_detectorAttrCountFull + thsc_numberOfDiagnostics
  else
      thsc_detectorLNwriteFormat   = "((" // trim (xyFormat) // "," // trim (compFormat) // ")"
      thsc_detectorLNwriteFormat   = trim (thsc_detectorLNwriteFormat) // ')'
      thsc_detectedRayRecordCount = thsc_detectorAttrCountFull
  end if

  allocate (thsc_detectedRayCountProcs   (0:thsc_globalNumProcs-1))
  allocate (thsc_detectedRayCountOffsets (0:thsc_globalNumProcs-1))
  allocate (thsc_beamPowerRescale        (1:thsc_numberOfBeams))
  if (thsc_globalMe == MASTER_PE) then
      allocate (thsc_detectedRayBucketCount  (1:thsc_numberOfDetectors))
      allocate (thsc_detectedRayBuckets      (1:thsc_detectedRayRecordCount, &
                                             1:thsc_detectedRayBucketSize,  &
                                             1:thsc_numberOfDetectors        ))
  end if
!
!
!     ...If requested, print some data.
!
!  
  if (thsc_printMain)      call thsc_printMainData      ()
  if (thsc_printPulses)    call thsc_printPulsesData    ()
  if (thsc_printBeams)     call thsc_printBeamsData     ()
  if (thsc_printDetectors) call thsc_printDetectorsData ()
!
!
!    ...Ready!
!
!
  return
end subroutine ThomsonScattering_init
