!!****if* source/diagnostics/XrayImaging/XrayImagingMain/Simple/XrayImaging_init
!!
!! NAME
!!  
!!  XrayImaging_init
!!
!! SYNOPSIS
!! 
!!  call XrayImaging_init ()
!!
!! DESCRIPTION
!!
!!  Perform various initializations for the X-ray imaging unit.
!!
!! ARGUMENTS
!!
!!***

subroutine XrayImaging_init ()

  use XrayImaging_data

  use PhysicalConstants_interface, ONLY : PhysicalConstants_get

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  use Grid_interface,              ONLY : Grid_getMinCellSizes, &
                                          Grid_getGeometry

  use Driver_interface,            ONLY : Driver_abortFlash, &
                                          Driver_getComm,    &
                                          Driver_getMype,    &
                                          Driver_getNumProcs

  use xray_interface,              ONLY : xray_detectorsCheck,     &
                                          xray_initBiggsLighthill, &
                                          xray_printDetectorsData, &
                                          xray_printMainData,      &
                                          xray_printSpeciesData,   &
                                          xray_setAtomNames,       &
                                          xray_setAtomWeights,     &
                                          xray_setupDetectors,     &
                                          xray_setupScreenXrays,   &
                                          xray_setupSpeciesData,   &
                                          xray_setupXrays

#include "XrayImaging.h"
#include "Flash.h"
#include "constants.h"

#ifdef FLASH_GRID_PARTICLES
#include "GridParticles.h"
#endif

  implicit none

  character (len = MAX_STRING_LENGTH) :: xyFormat, dgFormat

  logical :: grid1D
  logical :: grid2D
  logical :: grid3D
  logical :: gridCartesian
  logical :: gridCylindrical
  logical :: gridSpherical
  logical :: gridPolar

  integer :: rpGeometry

  real    :: shortestEdge

  real    :: minCellSizes (1:MDIM)
!
!
!     ...Check, if X-ray imaging is needed at all. If not, return at once.
!
!
  call RuntimeParameters_get ("useXrayImaging",     xray_useXrayImaging)

  if(.not. xray_useXrayImaging) return
!
!
!     ...Get the needed external data.
!
!
  call Driver_getMype        (GLOBAL_COMM,                        xray_globalMe                  )
  call Driver_getComm        (GLOBAL_COMM,                        xray_globalComm                )
  call Driver_getNumProcs    (GLOBAL_COMM,                        xray_globalNumProcs            )
  call Driver_getMype        (  MESH_COMM,                        xray_meshMe                    )
  call Driver_getComm        (  MESH_COMM,                        xray_meshComm                  )
  call Driver_getNumProcs    (  MESH_COMM,                        xray_meshNumProcs              )

  call RuntimeParameters_get ("basenm",                           xray_baseName                  )
  call RuntimeParameters_get ("xray_3Din2D",                      xray_3Din2D                    )
  call RuntimeParameters_get ("xray_cellWallThicknessFactor",     xray_cellWallThicknessFactor   )
  call RuntimeParameters_get ("xray_detectorDGwriteFormat",       xray_detectorDGwriteFormat     )
  call RuntimeParameters_get ("xray_detectorFileNameTimeStamp",   xray_detectorFileNameTimeStamp )
  call RuntimeParameters_get ("xray_detectorXYwriteFormat",       xray_detectorXYwriteFormat     )
  call RuntimeParameters_get ("xmin",                             xray_domainXmin                )
  call RuntimeParameters_get ("xmax",                             xray_domainXmax                )
  call RuntimeParameters_get ("ymin",                             xray_domainYmin                )
  call RuntimeParameters_get ("ymax",                             xray_domainYmax                )
  call RuntimeParameters_get ("zmin",                             xray_domainZmin                )
  call RuntimeParameters_get ("zmax",                             xray_domainZmax                )
  call RuntimeParameters_get ("xray_maxXrayCount",                xray_maxXrayCount              )
  call RuntimeParameters_get ("xray_numberOfDetectors",           xray_numberOfDetectors         )
  call RuntimeParameters_get ("xray_printDetectors",              xray_printDetectors            )
  call RuntimeParameters_get ("xray_printMain",                   xray_printMain                 )
  call RuntimeParameters_get ("xray_printSpecies",                xray_printSpecies              )
  call RuntimeParameters_get ("xray_printXrays",                  xray_printXrays                )
  call RuntimeParameters_get ("xray_recalculateCellData",         xray_recalculateCellData       )
  call RuntimeParameters_get ("xray_screenXrayBucketSize",        xray_screenXrayBucketSize      )
  call RuntimeParameters_get ("threadXrayTrace",                  xray_threadXrayTrace           )

  call PhysicalConstants_get ("Avogadro",                         xray_Avogadro                  )
  call PhysicalConstants_get ("Boltzmann",                        xray_Boltzmann                 )
!
!
!     ...Check for problems.
!
!
  if (xray_numberOfDetectors < 1) then
      call Driver_abortFlash ("XrayImaging_init: No X-ray detector defined!")
  end if

  if (xray_numberOfDetectors > XRAY_MAXDETECTORS) then
      call Logfile_stampMessage ("XrayImaging_init: ERROR")
      call Logfile_stampMessage ("# of detectors > maximum # of detector runtime parameters!")
      call Logfile_stampMessage ("Not enough detector runtime parameters created.")
      call Logfile_stampMessage ("Increase the maximum number of detector runtime parameters")
      call Logfile_stampMessage ("using the xray_maxDetectors=<number of detectors> setup option.")
      call Driver_abortFlash    ("XrayImaging_init: Not enough detector runtime parameters. See Log File!")
  end if
!
!
!     ...Set some needed data. Specify the infinite time and the thickness of
!        the cell walls. The cell wall thickness is dependent of the length of the
!        shortest possible cell edge.
!
!
  call Grid_getMinCellSizes (minCellSizes)

  shortestEdge = minval (minCellSizes (1:NDIM))

  xray_baseName               = adjustl (xray_baseName)                         ! to get ready to use 'trim'
  xray_cellWallThickness      = shortestEdge * xray_cellWallThicknessFactor     ! in cm
  xray_largestPositiveInteger = huge (1)                                        ! no units
  xray_largestPositiveReal    = huge (1.0)                                      ! no units
  xray_maxAttenuation         = - log (tiny (1.0)) - 1.0                        ! no units (-1.0 for safety)
  xray_notSetInteger          = - huge (1)                                      ! no units
  xray_notSetReal             = - huge (1.0)                                    ! no units
  xray_unitRoundoff           = epsilon (1.0)                                   ! no units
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

  if (grid3D .and. gridCartesian)   xray_gridGeometry = GRID_3DCARTESIAN
  if (grid2D .and. gridCartesian)   xray_gridGeometry = GRID_2DCARTESIAN
  if (grid1D .and. gridCartesian)   xray_gridGeometry = GRID_1DCARTESIAN
  if (grid3D .and. gridCylindrical) xray_gridGeometry = GRID_3DCYLINDRICAL
  if (grid2D .and. gridCylindrical) xray_gridGeometry = GRID_2DCYLINDRICAL
  if (grid1D .and. gridCylindrical) xray_gridGeometry = GRID_1DCYLINDRICAL
  if (grid3D .and. gridSpherical)   xray_gridGeometry = GRID_3DSPHERICAL
  if (grid2D .and. gridSpherical)   xray_gridGeometry = GRID_2DSPHERICAL
  if (grid1D .and. gridSpherical)   xray_gridGeometry = GRID_1DSPHERICAL
  if (grid3D .and. gridPolar)       xray_gridGeometry = GRID_3DPOLAR
  if (grid2D .and. gridPolar)       xray_gridGeometry = GRID_2DPOLAR
  if (grid1D .and. gridPolar)       xray_gridGeometry = GRID_1DPOLAR
!
!
!    ...Before proceeding, catch the unsupported geometries (not needed or not
!       yet implemented). Currently only 3D cartesian and 2D cylindrical geometries
!       are supported.
!
!
  if (xray_gridGeometry == GRID_2DCARTESIAN   .or. &
      xray_gridGeometry == GRID_1DCARTESIAN   .or. &
      xray_gridGeometry == GRID_3DCYLINDRICAL .or. &
      xray_gridGeometry == GRID_1DCYLINDRICAL .or. &
      xray_gridGeometry == GRID_3DSPHERICAL   .or. &
      xray_gridGeometry == GRID_2DSPHERICAL   .or. &
      xray_gridGeometry == GRID_1DSPHERICAL   .or. &
      xray_gridGeometry == GRID_3DPOLAR       .or. &
      xray_gridGeometry == GRID_2DPOLAR       .or. &
      xray_gridGeometry == GRID_1DPOLAR) then

      call Driver_abortFlash ('[XrayImaging_init] ERROR: unsupported geometry')
  end if
!
!
!    ...Catch an inconsistent geometry with respect to 3D in 2D X-ray imaging.
!
!
  if (xray_gridGeometry == GRID_2DCYLINDRICAL .and. .not.xray_3Din2D) then
      call Driver_abortFlash ('[XrayImaging_init] ERROR: 2D cylindrical domain without 3D in 2D not allowed')
  end if

  if (xray_3Din2D .and. xray_gridGeometry /= GRID_2DCYLINDRICAL) then
      call Driver_abortFlash ('[XrayImaging_init] ERROR: Bad 3D in 2D domain geometry')
  end if

  if (xray_3Din2D .and. xray_domainXmin /= 0.0) then
      call Driver_abortFlash ('[XrayImaging_init] ERROR: Bad 3D in 2D radial domain minimum. Should be = 0!')
  end if
!
!
!     ...The following data is needed for moving the X-rays from block to block using
!        the grid particles unit. Note the switch in the particles index list in case of
!        3D in 2D X-ray tracing, which mapps the X-ray's z-coordinate to the 2D cylindrical
!        grid y-coordinate.
!
!
#ifdef FLASH_GRID_PARTICLES
  xray_particleIndexCount = GRPT_ALL

  xray_particleIndexList (1:GRPT_ALL) = GRPT_RESET

  if (xray_3Din2D) then
      xray_particleIndexList (GRPT_POSX_IND) = XRAY_POSR
      xray_particleIndexList (GRPT_POSY_IND) = XRAY_POSZ
      xray_particleIndexList (GRPT_POSZ_IND) = XRAY_POSY  ! necessary -> gives (unused) index within allowed range
  else
      xray_particleIndexList (GRPT_POSX_IND) = XRAY_POSX
      xray_particleIndexList (GRPT_POSY_IND) = XRAY_POSY
      xray_particleIndexList (GRPT_POSZ_IND) = XRAY_POSZ
  end if

  xray_particleIndexList (GRPT_BLK_IND ) = XRAY_BLCK
  xray_particleIndexList (GRPT_PROC_IND) = XRAY_PROC
  xray_particleIndexList (GRPT_TAG_IND ) = XRAY_TAGS
#endif
!
!
!     ...Initialize the opacity data. This has to be done before the species data is
!        set up. Setting up the species data requires opacity evaluations.
!
!
  call xray_initBiggsLighthill ()
!
!
!     ...Set up several arrays and data associated with it.
!
!
  call xray_setAtomNames     ()
  call xray_setAtomWeights   ()
  call xray_setupDetectors   ()
  call xray_setupXrays       ()
  call xray_setupScreenXrays ()
  call xray_setupSpeciesData ()   ! has to be called after setting up detectors
!
!
!    ...Set the file name for monitoring the X-ray imaging progress.
!
!
  xray_monitorFileName = trim (xray_baseName) // "XrayImagingMonitor.dat"
!
!
!     ...Prepare the format for writing lines of data to the detector(s). Allocate the needed
!        array on the master processor to be used for flushing the screen X-rays to disk
!        (allocate single sized array on the other nodes to avoid crashes in debug mode).
!
!
  write (xyFormat,'(i1,a)') 2, xray_detectorXYwriteFormat
  write (dgFormat,'(i1,a)') 1, xray_detectorDGwriteFormat

  xray_detectorLNwriteFormat = "(" // trim (xyFormat) // "," // trim (dgFormat) // ")"
  xray_detectorLNwriteFormat = trim (xray_detectorLNwriteFormat)

  if (xray_globalMe == MASTER_PE) then
      allocate (xray_screenXrayCountOffsets (0:xray_globalNumProcs-1))
      allocate (xray_screenXrayCountProcs   (0:xray_globalNumProcs-1))
      allocate (xray_screenXrayBucketCount  (1:xray_numberOfDetectors))
      allocate (xray_screenXrayBuckets      (1:3,                          &  ! (x,y,I)
                                             1:xray_screenXrayBucketSize,  &
                                             1:xray_numberOfDetectors      ))
  else
      allocate (xray_screenXrayCountOffsets (0:0))
      allocate (xray_screenXrayCountProcs   (0:0))
      allocate (xray_screenXrayBucketCount  (1:1))
      allocate (xray_screenXrayBuckets      (1:1,1:1,1:1))
  end if
!
!
!     ...If requested, print some data.
!
!  
  if (xray_printMain)      call xray_printMainData      ()
  if (xray_printDetectors) call xray_printDetectorsData ()
  if (xray_printSpecies)   call xray_printSpeciesData   ()
!
!
!     ...Last minute checks, if everything is ok. This has to follow after the
!        printing section above, in order for the user to see what is wrong.
!        If, for example, the detectors checking is done during the setup of
!        the detectors and before the printing, the user cannot consult the
!        detectors printout file to see what is wrong.
!
!  
  call xray_detectorsCheck ()
!
!
!    ...Ready!
!
!
  return
end subroutine XrayImaging_init
