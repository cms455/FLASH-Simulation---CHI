!!****if* source/diagnostics/ThomsonScattering/ThomsonScatteringMain/WithRayTracing/Detectors/thsc_setupDetectors
!!
!! NAME
!!
!!  thsc_setupDetectors
!!
!! SYNOPSIS
!!
!!  call thsc_setupDetectors ()
!!
!! DESCRIPTION
!!
!!  Sets up and characterizes the Thomson scattering detectors to be used in the simulation.
!!
!! ARGUMENTS
!!
!! NOTES
!!
!!  All needed info is read in as runtime parameters.
!!
!!***

subroutine thsc_setupDetectors ()

  use Driver_interface,            ONLY : Driver_abortFlash

  use thsc_interface,              ONLY : thsc_detectorsCheck,        &
                                          thsc_detectorsInfo,         &
                                          thsc_initializeDetectors,   &
                                          thsc_setDetectorFileNames
  
  use ThomsonScattering_data,      ONLY : thsc_detectors,          &
                                          thsc_detectorsAreSetup,  &
                                          thsc_degrees2rad,        &
                                          thsc_gridGeometry,       &
                                          thsc_nanometers2cm,      &
                                          thsc_numberOfDetectors,  &
                                          thsc_numberOfLaserBeams, &
                                          thsc_speedOfLight

  use Logfile_interface,           ONLY : Logfile_stampMessage

  use RuntimeParameters_interface, ONLY : RuntimeParameters_get

  implicit none

#include "ThomsonScattering.h"
#include "Flash.h"
#include "constants.h"

  character :: semiAxisMajorTorsionAxis
  character (len =  MAX_STRING_LENGTH) :: parameterString

  logical :: badGeometry
  logical :: detectors2D, detectors3D
  logical :: noRayDeflection, noRayPowerLoss
  logical :: screenSpectralFlux, screenWavelengths
  logical :: skipTimeResolve
  logical :: useRelativityTerm

  integer :: detector
  integer :: laserBeam
  integer :: numberOfRays
  integer :: numberOfSpecPoints

  real    :: lensSemiAxisMajor
  real    :: lensX
  real    :: lensY
  real    :: lensZ
  real    :: semiAxisMajorTorsionAngle
  real    :: targetSemiAxisMajor
  real    :: targetSemiAxisMinor
  real    :: targetX
  real    :: targetY
  real    :: targetZ
  real    :: wavelengthMax
  real    :: wavelengthMin
!
!
!     ...Currently the Thomson scattering code uses only one detector, so setting the number of
!        detectors > 1 will result in code abortion.
!
!
  if (thsc_numberOfDetectors < 1) then
      call Driver_abortFlash ("thsc_setupDetectors: No detector defined!")
  end if

  if (thsc_numberOfDetectors > THSC_MAXDETECTORS) then
      call Logfile_stampMessage ("thsc_setupDetectors: ERROR")
      call Logfile_stampMessage ("# of detectors > maximum # of detector runtime parameters!")
      call Logfile_stampMessage ("Not enough detector runtime parameters created.")
      call Logfile_stampMessage ("Increase the maximum number of detector runtime parameters")
      call Logfile_stampMessage ("using the thsc_maxDetectors=<number of detectors> setup option.")
      call Driver_abortFlash    ("thsc_setupDetectorBeams: Not enough detector runtime parameters. See Log File!")
  end if
!
!
!     ...Determine the geometrical nature of the detectors.
!
!  
  detectors2D = (thsc_gridGeometry == GRID_2DCARTESIAN)
  detectors3D = (thsc_gridGeometry == GRID_3DCARTESIAN)

  badGeometry = (.not.detectors2D .and. .not.detectors3D)

  if (badGeometry) then
      call Driver_abortFlash ("thsc_setupDetectors: Bad geometry for Thomson scattering detectors!")
  end if
!
!
!     ...Allocate the detectors array and initialize all detectors.
!
!  
  allocate (thsc_detectors (1:thsc_numberOfDetectors))
  
  call thsc_initializeDetectors ()
!
!
!     ...Read the detector runtime parameters.
!
!  
  do detector = 1, thsc_numberOfDetectors

     write (parameterString,'(a,i0)') "thsc_detectorLaserBeamNumber_", detector
     call RuntimeParameters_get (parameterString, laserBeam)

     write (parameterString,'(a,i0)') "thsc_detectorLensSAMajor_", detector
     call RuntimeParameters_get (parameterString, lensSemiAxisMajor)

     write (parameterString,'(a,i0)') "thsc_detectorLensX_", detector
     call RuntimeParameters_get (parameterString, lensX)

     write (parameterString,'(a,i0)') "thsc_detectorLensY_", detector
     call RuntimeParameters_get (parameterString, lensY)

     write (parameterString,'(a,i0)') "thsc_detectorLensZ_", detector
     call RuntimeParameters_get (parameterString, lensZ)

     write (parameterString,'(a,i0)') "thsc_detectorNoRayDeflection_", detector
     call RuntimeParameters_get (parameterString, noRayDeflection)

     write (parameterString,'(a,i0)') "thsc_detectorNoRayPowerLoss_", detector
     call RuntimeParameters_get (parameterString, noRayPowerLoss)

     write (parameterString,'(a,i0)') "thsc_detectorNumberOfRays_", detector
     call RuntimeParameters_get (parameterString, numberOfRays)

     write (parameterString,'(a,i0)') "thsc_detectorNumberOfSpecPoints_", detector
     call RuntimeParameters_get (parameterString, numberOfSpecPoints)

     write (parameterString,'(a,i0)') "thsc_detectorScreenSpectralFlux_", detector
     call RuntimeParameters_get (parameterString, screenSpectralFlux)

     write (parameterString,'(a,i0)') "thsc_detectorScreenWavelengths_", detector
     call RuntimeParameters_get (parameterString, screenWavelengths)

     write (parameterString,'(a,i0)') "thsc_detectorSAMajorTorsAngle_", detector
     call RuntimeParameters_get (parameterString, semiAxisMajorTorsionAngle)

     write (parameterString,'(a,i0)') "thsc_detectorSAMajorTorsAxis_", detector
     call RuntimeParameters_get (parameterString, semiAxisMajorTorsionAxis)

     write (parameterString,'(a,i0)') "thsc_detectorSkipTimeResolve_", detector
     call RuntimeParameters_get (parameterString, skipTimeResolve)

     write (parameterString,'(a,i0)') "thsc_detectorTargetSAMajor_", detector
     call RuntimeParameters_get (parameterString, targetSemiAxisMajor)

     write (parameterString,'(a,i0)') "thsc_detectorTargetSAMinor_", detector
     call RuntimeParameters_get (parameterString, targetSemiAxisMinor)

     write (parameterString,'(a,i0)') "thsc_detectorTargetX_", detector
     call RuntimeParameters_get (parameterString, targetX)

     write (parameterString,'(a,i0)') "thsc_detectorTargetY_", detector
     call RuntimeParameters_get (parameterString, targetY)

     write (parameterString,'(a,i0)') "thsc_detectorTargetZ_", detector
     call RuntimeParameters_get (parameterString, targetZ)

     write (parameterString,'(a,i0)') "thsc_detectorUseRelativityTerm_", detector
     call RuntimeParameters_get (parameterString, useRelativityTerm)

     write (parameterString,'(a,i0)') "thsc_detectorWavelengthMin_", detector
     call RuntimeParameters_get (parameterString, wavelengthMin)

     write (parameterString,'(a,i0)') "thsc_detectorWavelengthMax_", detector
     call RuntimeParameters_get (parameterString, wavelengthMax)
!
!
!     ...Catch any bad data at this point.
!
!  
     if (laserBeam < 1 .or. laserBeam > thsc_numberOfLaserBeams) then
         write (*,*) ' Detector # , laser beam = ',detector, laserBeam
         call Driver_abortFlash ("thsc_setupDetectors: Bad laser beam ID specified!")
     end if

     if (numberOfRays < 1) then
         write (*,*) ' Detector # , number of rays = ',detector, numberOfRays
         call Driver_abortFlash ("thsc_setupDetectors: Bad number of rays specified!")
     end if

     if (numberOfSpecPoints < 2) then
         write (*,*) ' Detector # , number of spectral points = ',detector, numberOfSpecPoints
         call Driver_abortFlash ("thsc_setupDetectors: Bad number of spectral points specified!")
     end if

     if (wavelengthMin > wavelengthMax) then
         write (*,*) ' Detector # , minimum spectral wavelength = ',detector, wavelengthMin
         write (*,*) ' Detector # , maximum spectral wavelength = ',detector, wavelengthMax
         call Driver_abortFlash ("thsc_setupDetectors: No wavelength spectral range specified!")
     end if
!
!
!     ...Bad 2D detector data.
!
!  
     if (detectors2D) then

         if (targetSemiAxisMajor <= 0.0) then
             write (*,*) ' Detector # , target semiaxis length = ',detector, targetSemiAxisMajor
             call Driver_abortFlash ("thsc_setupDetectors: target semiaxis length <= 0!")
         end if

         if (lensSemiAxisMajor <= 0.0) then
             write (*,*) ' Detector # , lens semiaxis length = ',detector, lensSemiAxisMajor
             call Driver_abortFlash ("thsc_setupDetectors: lens semiaxis length <= 0!")
         end if

     end if
!
!
!     ...Bad 3D detector data.
!
!  
     if (detectors3D) then

         if (targetSemiAxisMajor <= 0.0) then
             write (*,*) ' Detector # , target major semiaxis length = ',detector, targetSemiAxisMajor
             call Driver_abortFlash ("thsc_setupDetectors: target major semiaxis length <= 0!")
         end if

         if (targetSemiAxisMinor <= 0.0) then
             write (*,*) ' Detector # , target minor semiaxis length = ',detector, targetSemiAxisMinor
             call Driver_abortFlash ("thsc_setupDetectors: target minor semiaxis length <= 0!")
         end if

         if (targetSemiAxisMajor < targetSemiAxisMinor) then
             write (*,*) ' Detector # ',detector,' has target major < minor semiaxis lengths'
             call Driver_abortFlash ("thsc_setupDetectors: target semiaxes lengths out of order (major < minor)!")
         end if

         if (lensSemiAxisMajor <= 0.0) then
             write (*,*) ' Detector # , lens major semiaxis length = ',detector, lensSemiAxisMajor
             call Driver_abortFlash ("thsc_setupDetectors: lens major semiaxis length <= 0!")
         end if

         if ((semiAxisMajorTorsionAngle < 0.0) .or. (semiAxisMajorTorsionAngle > 360.0)) then
             write (*,*) ' Detector # , major semiaxis torsion angle = ',detector, semiAxisMajorTorsionAngle
             call Driver_abortFlash ("thsc_setupDetectors: invalid major semiaxis torsion angle!")
         end if

         if (      (semiAxisMajorTorsionAxis /= 'x') &
             .and. (semiAxisMajorTorsionAxis /= 'y') &
             .and. (semiAxisMajorTorsionAxis /= 'z') ) then
              write (*,*) ' Detector # , major semiaxis torsion axis = ',detector, semiAxisMajorTorsionAxis
              call Driver_abortFlash ("thsc_setupDetectors: invalid major semiaxis torsion axis!")
         end if

     end if
!
!
!     ...Perform some unit conversions.
!
!
     semiAxisMajorTorsionAngle = semiAxisMajorTorsionAngle * thsc_degrees2rad        ! convert to radians
     wavelengthMin             = wavelengthMin             * thsc_nanometers2cm      ! convert to cm
     wavelengthMax             = wavelengthMax             * thsc_nanometers2cm      ! convert to cm
!
!
!     ...Store detector beam data obtained so far into appropriate places. Allocate unnamed consecutive
!        memory sections through pointers for the recording spectrum wavelengths and angular frequencies.
!
!  
     thsc_detectors (detector) % laserBeam                 = laserBeam
     thsc_detectors (detector) % lensSemiAxisMajor         = lensSemiAxisMajor               ! in cm
     thsc_detectors (detector) % lensX                     = lensX                           ! in cm
     thsc_detectors (detector) % lensY                     = lensY                           ! in cm
     thsc_detectors (detector) % lensZ                     = lensZ                           ! in cm
     thsc_detectors (detector) % noRayDeflection           = noRayDeflection
     thsc_detectors (detector) % noRayPowerLoss            = noRayPowerLoss
     thsc_detectors (detector) % numberOfRays              = numberOfRays
     thsc_detectors (detector) % numberOfSpecPoints        = numberOfSpecPoints
     thsc_detectors (detector) % screenSpectralFlux        = screenSpectralFlux
     thsc_detectors (detector) % screenWavelengths         = screenWavelengths
     thsc_detectors (detector) % semiAxisMajorTorsionAngle = semiAxisMajorTorsionAngle       ! in radians
     thsc_detectors (detector) % semiAxisMajorTorsionAxis  = semiAxisMajorTorsionAxis        ! one character
     thsc_detectors (detector) % skipTimeResolve           = skipTimeResolve
     thsc_detectors (detector) % targetSemiAxisMajor       = targetSemiAxisMajor             ! in cm
     thsc_detectors (detector) % targetSemiAxisMinor       = targetSemiAxisMinor             ! in cm
     thsc_detectors (detector) % targetX                   = targetX                         ! in cm
     thsc_detectors (detector) % targetY                   = targetY                         ! in cm
     thsc_detectors (detector) % targetZ                   = targetZ                         ! in cm
     thsc_detectors (detector) % useRelativityTerm         = useRelativityTerm
     thsc_detectors (detector) % wavelengthMax             = wavelengthMax                   ! in cm
     thsc_detectors (detector) % wavelengthMin             = wavelengthMin                   ! in cm

     allocate (thsc_detectors (detector) % omegas         (1:numberOfSpecPoints))            ! pointer to array
     allocate (thsc_detectors (detector) % omegasBin      (1:numberOfSpecPoints))            ! pointer to array
     allocate (thsc_detectors (detector) % scatteredPower (1:numberOfSpecPoints))            ! pointer to array
     allocate (thsc_detectors (detector) % wavelengths    (1:numberOfSpecPoints))            ! pointer to array

  enddo
!
!
!     ...Set the detector file names.
!
!  
  call thsc_setDetectorFileNames ()
!
!
!     ...Extract more detector info (if needed) and check the gathered detector data.
!        These routines call geometry specific subroutines.
!
!  
  call thsc_detectorsInfo  ()
  call thsc_detectorsCheck ()
!
!
!     ...Set detectors status indicator.
!
!
  thsc_detectorsAreSetup = .true.
!
!
!     ...Ready!
!
!
  return
end subroutine thsc_setupDetectors
